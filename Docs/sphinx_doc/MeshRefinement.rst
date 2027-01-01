
 .. role:: cpp(code)
    :language: c++

 .. _MeshRefinement:

Mesh Refinement
===============

ERF also allows both dynamic and static mesh refinement with sub-cycling in time at finer levels of refinement.
Arbitrary integer refinement ratios are allowed although typically ratios of 2, 3 or 4 are used; refinement can also be anisotropic,
allowing refinement in one coordinate direction but not another.

We utilize two-way coupling, in which the coarse solution is used to provide boundary conditions for the fine solution
and the fine solution is averaged down onto the coarser level.  In addition, we reflux all advected scalars to ensure conservation.
Over terrain the momenta are averaged down as mass fluxes, with every equation set: the horizontal ones weighted by
the face areas, and the vertical one as the flux :math:`\Omega` through the terrain-following faces, from which the
coarse :math:`\rho w` is rebuilt with the coarse metric terms. The covered coarse cells so carry the fine mass fluxes;
a plain average of :math:`\rho w` would not fit the coarse :math:`\rho u` and metric terms on sloping ground.
(With immersed forcing, ``erf.if_average_down = fluid_mass`` weights that average by the fluid mass of the fine cells,
which gives up conservation over the covered partial cells; see :ref:`Forcings <Forcings>`.)
For coarse-to-fine communication we provide "ghost cell" data for cell-centered data and tangential momentum components to
the fine level by interpolating in space and time outside the region covered by the fine level.
Except on the x- and y- coarse-fine faces of fully compressible levels on a flat mesh under two-way coupling,
which the fine level advances itself (see :ref:`subsec:cf-fine-momentum` below), we also interpolate the normal momentum from coarse
to fine on the coarse-fine interface itself;
this ensures mass conservation since the normal momentum is in fact the flux for the density field.
Next to a wall that interpolation is linear in :math:`z` and does not know the log profile, so the fine face at the
wall gets too much flow. With ``erf.cf_loglaw_fill = true`` (constant dz; the immersed surface, or a
``surface_layer`` bottom; not EB terrain) the flux of the first coarse face above the wall is shared among its fine
sub-faces in proportion to the integral of :math:`\ln(1 + z/z_0)` over the fluid part of each, :math:`z` the
height above the wall, with :math:`z_0` from ``erf.cf_loglaw_z0`` (by default ``erf.if_z0`` with immersed forcing,
else the inputs' ``erf.most.z0`` or ``erf.zlo.most.z0``). A half-solid sub-face of an immersed surface so carries its
fluid share. The flux of every coarse face is kept, so the average down of the coarse/fine faces still returns the
coarse values; the faces above the wall face keep the linear interpolation, as does the relax region
(``erf.cf_width`` beyond ``erf.cf_set_width``), a fine box that does not reach the bottom of the domain, and a wall
coarse face none of whose fine sub-faces is open (the two levels disagree on the surface by a coarse cell, the case
``erf.if_cf_mismatch_warning`` reports).
On a flat neutral two-level case (20 m over 10 m, surface layer, :math:`z_0 = 0.1` m) the linear fill puts the
first fine cell at the inflow edge of the patch 17 % above the log profile through the coarse first cell and the
second 8 % below it; the share puts both within 4 %, and the first-cell wind then varies by 0.6 % along the patch
instead of 7 %.
In order to ensure that the fine momentum on the coarse-fine boundary stays consistent with the
interpolated coarse values throughout a fine timestep, we also interpolate the source term for
the normal momentum on the coarse-fine interface.

A fine face that lies on a physical (non-periodic) domain face is not a coarse-fine face, even where
the refined level touches the domain face.  On an anelastic or pseudo-incompressible level, every
fill of the level's momenta on the coarse-fine interface from the coarse level (at the start of a
fine step, and in the projection before it solves) also reaches the fine faces on the domain face;
ERF keeps the level's own normal momentum on those faces across the fill, whatever the boundary
type.  On an inflow face (``<face>.type = "Inflow"``) that is the boundary value, which the
projection keeps, so the momentum the projection balances is the one every later fill and the
scalar advection see.  This matters when the inflow varies along the face, as with
``erf.input_bndry_planes``; with a uniform ``<face>.velocity`` the boundary value and the value
interpolated from the coarse level agree.  On an outflow face it is the value the
last projection balanced against the cells next to it; taking the coarse value there instead left a
divergence in the last fine column for the first stage of the next step to advect with.

On an inflow face fed by boundary planes the boundary value of a refined level must also carry the
flux of the coarse level through it.  The coarse level's faces under the refined level are averaged down from the fine faces,
and the coarse level sets its own face on the inflow face again at every step; a difference between
the two is left in the first coarse column, and the coarse projection sends it out through the
uncovered coarse level, the top of the refined level included.  So the normal velocity on the fine
faces of a face fed by boundary planes is rebuilt in each plane cell from the plane value and
slopes along the face (the plane value plus, in each tangential direction, the slope times the
offset of the fine face from the plane cell center), whose mean over the fine faces of a plane
cell is the plane value.  The slopes are monotonized-central (the centered difference, limited to
twice each one-sided difference and zero at a local extremum, so flat in the end cells of a
direction that is not periodic), and both are scaled by one factor per plane cell so that its
corners stay within the range of the plane cell and its four neighbors: no fine face takes a value
the planes around it do not hold, so turbulent planes cannot reverse the flow on part of an inflow
face, while the mean is kept and a linear profile is reproduced.  Linear interpolation between the plane cell centers, which every other
component takes, does not keep that mean: with a refinement ratio of 2 it differs from the plane by
an eighth of the second difference along the face, and in anelastic runs this flux came back at
every coarse step and left through the top of the refined level as a mean vertical velocity that grew
in time.

With acoustic substepping, interpolating linearly in time between the coarse level's old and new
momenta is not enough: over a time step the density flux through a face is the time integral of the
momentum on that face over the acoustic substeps, and the coarse level's integral uses what the
momentum actually did, which acoustic waves crossing the face make far from linear. So, without
terrain or with terrain that does not move, the coarse level records the
flux through each face under the fine level's coarse-fine faces over each acoustic substep of its
last RK stage. On its coarse-fine faces the fine level then uses the average of those fluxes over
each of its own substeps, interpolated conservatively in space, and in the vertical sets the normal
momentum (with terrain, the contravariant flux Omega) at the end of each substep from the same
record. The fine fluxes through the interface then add up, over the coarse step, to the coarse ones,
and the total mass is conserved to round-off.  Under two-way coupling on a flat mesh this is done only on the
z coarse-fine faces of a level that stops inside the domain in z: the fine level advances its x- and y-
coarse-fine faces itself (see :ref:`subsec:cf-fine-momentum`).  Setting ``erf.cf_flux_history = false`` (the default
is ``true``) goes back to interpolating the coarse momentum linearly in time on these faces; it is
not done with moving terrain.  With terrain it is done under one-way coupling as well as two-way, so that
the fine level sees the same fluxes through its coarse-fine faces whichever coupling is used; on a flat mesh
it is done on all coarse-fine faces under one-way coupling.

Under two-way coupling each level is refluxed and averaged down onto the level below it at the end of
each step of that coarser level, once the finer level's substeps have caught up with it.  The flux register
of the interface is reset at the start of that coarse step, so it then holds exactly the fluxes of that step
and of the fine substeps inside it; this holds for any number of levels.

When using the anelastic or pseudo-incompressible approximation, interpolating the source term for
the normal momentum on the coarse-fine interface (described above) also ensures that the computation of
the updates to the fine momentum does not use any values of the perturbational pressure from the coarser
level.  At these levels each level's projection gives its own perturbational pressure, which is not
synchronized between levels.

Note that any tagged region will be covered by one or more boxes.  The user may
specify the refinement criteria and/or region to be covered, but not the decomposition of the region into
individual grids.

See the `Gridding`_ section of the AMReX documentation for details of how individual grids are created.

By default the boxes covering a tagged region span the full vertical extent of
that region, i.e. the grids are not decomposed in the z direction; see
:ref:`subsec:no-vertical-decomposition` for the parameters that control this.

.. _`Gridding`: https://amrex-codes.github.io/amrex/docs_html/ManagingGridHierarchy_Chapter.html

.. note::

   Three different things are easily conflated when talking about the vertical
   direction, and they are controlled by three different sets of parameters.

   **Refining in z** means changing the grid spacing: the finer level has
   :math:`dz_{fine} = dz_{coarse} / r_z`, where :math:`r_z` is the refinement
   ratio in the z direction.  Creating a level greater than 0 over some region
   does *not* by itself imply that dz changes there.  We nevertheless say that
   such a region is "refined", so the word is used for both ideas; whether the
   vertical spacing actually changes is a separate question, decided only by the
   refinement ratio.  ``amr.ref_ratio`` sets one ratio per level which is then
   applied in all three directions, so using it always refines in z as well.  To
   create finer levels without changing dz, use ``amr.ref_ratio_vect`` with 1 in
   the third slot, for example

   ::

          amr.max_level = 1
          amr.ref_ratio_vect = 2 2 1

   which refines by a factor of 2 horizontally while leaving the vertical grid
   spacing of the fine level equal to that of the coarse level.  Initialization
   from WRF input files supports either choice: a wrfinput file for a nest carries
   the same eta levels as its parent, so if the refinement ratio in z is greater
   than 1 then ERF interpolates the file onto the finer vertical grid as it reads
   it.  See :ref:`sec:nested-wrfinput`.

   **The vertical extent of the refined region** -- how much of the depth of the
   domain the finer level covers -- is a property of the region being tagged, not
   of the refinement ratio.  It is set by the refinement box for static
   refinement (see :ref:`subsec:full-depth-refinement`) and by the tagging
   criterion, optionally buffered in z, for dynamic refinement (see
   :ref:`subsec:dynamic-full-depth`).  It can also be set once and for all with
   ``amr.refine_whole_domain_dir``, which makes every level greater than 0 cover
   the entire domain in a chosen direction regardless of how the cells were
   tagged; see :ref:`subsec:refine-whole-domain-dir`.

   **The vertical decomposition of that region into individual grids** -- whether
   the region is chopped in z into several boxes so that they can be distributed
   across processors -- is yet another question, controlled by
   ``amr.no_box_split_dir``, which ERF sets to 2 by default so that no such
   chopping occurs, and, when that is disabled, by ``amr.max_grid_size_z`` and
   ``amr.refine_grid_layout_z``; see :ref:`subsec:no-vertical-decomposition`.

   A level can therefore be created with the same dz as its parent, spanning the
   full depth of the domain, in boxes that are not split vertically -- and each of
   those three statements is arranged by a different parameter.

.. _subsec:cf-fine-momentum:

Fine-owned momentum on coarse-fine faces
----------------------------------------

Under two-way coupling, on fully compressible levels on a flat mesh (constant or stretched dz, without EB), with
or without acoustic substepping, the fine level owns the normal momentum on its x- and y- coarse-fine faces and
advances it in time with a composite control volume.  Under one-way coupling there is no composite solution: the
fine level takes the coarse fluxes on these faces (see above).

Under two-way coupling the composite solution is the fine level where there is one and the coarse level
elsewhere. The control volume of a coarse-fine face therefore runs from the center of the uncovered coarse cell
:math:`I-1` beside it to the center of the first fine cell :math:`f_1`, a width
:math:`h = (\Delta x_c + \Delta x_f)/2`. The composite divergence takes the mass and :math:`\rho\theta`
fluxes through the face into :math:`I-1` and :math:`f_1`. The gradient that is its negative adjoint,
:math:`G = -W^{-1} D^T` with :math:`W` the face volumes, is the one over that control volume:

.. math::

   \frac{\partial (\rho u)}{\partial t} = -\frac{p_{f_1} - p_{c,I-1}}{h}
   \qquad \text{(fine level on the high side of the face)}.

With a gradient and divergence that are adjoint, the semi-discrete acoustic subsystem conserves the discrete
acoustic energy (the kinetic energy of the faces and the potential energy of the cells, each over its volume)
across the interface as it does inside each level. The coarse level advances the same face with its own
gradient, from :math:`I-1` to the covered cell :math:`I` over :math:`\Delta x_c`. If the fine level takes
that momentum, or the fluxes the coarse level moved with it, the gradient and divergence are not adjoint at
the interface, and the interface is a source of acoustic energy.

So the fine level advances these faces itself, in every RK stage, with the composite gradient. It does so in
both of the parts the substeps split the pressure into: the stage perturbation pressure :math:`p'` in the slow
right-hand side, and the change of :math:`\rho\theta` since the stage in the acoustic substeps (extrapolated
with ``erf.beta_d`` as the substeps extrapolate their own). Each level's :math:`p'` is taken relative to its
own base state, so that where the level is also refined in z the coarse cell's hydrostatic pressure does not
enter the gradient.  Inside each level the gradient is of the full pressure (with the default
``erf.use_pert_pres_gradient = false``), so the two agree only where the base state :math:`p_0` is the same
function of height on both levels and does not vary horizontally across the interface, as in a base state
made from a sounding or a hydrostatic profile; a base state that varies horizontally adds the jump of :math:`p_0` across the interface to the gradient there.  The map factor is
applied at the face, over the distance :math:`h` in the computational coordinates, as in the interior; this has
not been tested with map factors that differ from one. These faces are not set from the coarse level when the
fine level is filled, and the coarse level's fluxes are not imposed on them.  Nor are the fine x- and y- faces
that lie on a physical (non-periodic) domain face, which are not coarse-fine faces (see above): on these levels
the fine level keeps the value its own boundary conditions and update give there, also on an outflow face,
where the fill used to set it from the interpolated coarse momentum.

The pressure of the uncovered coarse cell :math:`I-1` pushes on two sides: on its coarse face away from the fine
level, which the coarse level advances, and on the fine coarse-fine faces. The gradient being the adjoint of the
divergence makes these forces cancel in space; they cancel in time, and the composite momentum is conserved,
only if both sides apply the same impulse of that pressure over the coarse step. Only the last RK stage of a
step enters its update, so on its last stage the fine level applies the coarse pressure as the coarse level
applied it:

* with acoustic substeps on both levels, the coarse level applies one forward-backward value in each of its
  substeps (with its ``erf.beta_d`` extrapolation), and each fine substep takes the mean of that over its own
  interval, without extrapolating it again;
* on a coarse level without substeps, its last stage applies the pressure of its stage state over the whole
  step, and the fine level takes that;
* on a fine level without substeps under a coarse level with them, the fine level takes the mean over its step
  of the pressure the coarse substeps applied.

On its earlier stages the fine level interpolates the coarse pressure, which the coarse level records over the
substeps of its last stage (without substeps, at the start and end of it), linearly in time. Interpolating it
on the last stage too, with the fine level's own extrapolation, differs from the applied impulse by about a
quarter of a coarse substep times the change of the pressure, and the composite momentum then follows the
pressure at the interface.

After each step of the coarse level the coarse level takes the momentum on these faces from the fine level by
averaging down, so that the two levels agree on the one composite momentum there. The coarse level advanced
:math:`\rho` and :math:`\rho\theta` in the uncovered cells :math:`I-1` with its own momentum on these faces,
which is not the momentum the fine level moved mass and :math:`\rho\theta` with, so both are refluxed onto the
uncovered coarse cells. The composite mass and :math:`\rho\theta` are then conserved to round-off, and a
uniform flow stays uniform to round-off also when the fine level is refined in z.

The z coarse-fine faces of a level that stops inside the domain in z keep the coarse flux history above.
With terrain, EB, or anelastic or pseudo-incompressible levels the coarse-fine faces are treated as described
above. The input ``erf.momentum_reflux`` (an earlier correction that refluxed the pressure impulse on these
faces) has been removed: setting it to ``true`` stops the run, and setting it to ``false`` gives a warning.

Static Mesh Refinement
----------------------

For static refinement, we can control the placement of grids by specifying
the low and high extents (in physical space or index space) of each box.

The following example demonstrates how to tag regions for static refinement.
In this first example, all cells in the region ((1200,1400,0.)(3000,2400,2048.))
and in the region ((3200,3400,0.)(4000,4000,2048.)) are tagged for
one level of refinement.

::

          amr.max_level = 1
          amr.ref_ratio = 2

          erf.refinement_indicators = box1 box2

          erf.box1.in_box_lo = 1200 1400 0
          erf.box1.in_box_hi = 3000 2400 2048
          erf.box1.max_level = 1

          erf.box2.in_box_lo = 3200 3400 0
          erf.box2.in_box_hi = 4000 4000 2048
          erf.box2.max_level = 1

It is possible to refine the box by multiple levels, and to have different levels of refinement for different boxes. For example, if we set

::

          amr.max_level = 2
          amr.ref_ratio = 2 2

          erf.refinement_indicators = box1 box2

          erf.box1.in_box_lo = 1200 1400 0
          erf.box1.in_box_hi = 3000 2400 2048
          erf.box1.max_level = 1

          erf.box2.in_box_lo = 3200 3400 0
          erf.box2.in_box_hi = 4000 4000 2048
          erf.box2.max_level = 2

box1 is refined up to level 1, but box2 is refined up to level 2. If no max_level is specified for a
refinement indicator, the region is refined up to the maximum level specified in ``amr.max_level``.
If a box indicator's ``max_level`` is above ``amr.max_level`` (for example an inputs file written for
more levels than the run has), a box given in real space (``in_box_lo``/``in_box_hi``) is refined up to
``amr.max_level``, while a box given in index space (``in_box_lo_indices`` or ``in_box_lo_indices_crse``)
stops the run, since its indices belong to a level the run does not have. A real-space box so lowered is
ignored, with a message, where level ``amr.max_level`` is read from ``nc_init_file_<lev>`` files.
A box whose ``in_box_hi`` does not exceed ``in_box_lo`` in every direction, or that lies outside the
domain, stops the run.
Error messages are generated to help users adjust the refinements to create a valid box at each level.


We note that instead of specifying the physical extent enclosed, we can instead specify the indices of
the bounding box of the refined region in the index space of that fine level.
To do this we use
``in_box_lo_indices`` and ``in_box_hi_indices`` instead of ``in_box_lo`` and ``in_box_hi``.
If we want to refine the inner region (spanning half the width in each direction) by one level of
factor 2 refinement, and the domain has 32x64x8 cells at level 0 covering the domain, then we would set

::

          amr.max_level = 1
          amr.ref_ratio = 2

          erf.refinement_indicators = box1

          erf.box1.in_box_lo_indices = 16 32  4
          erf.box1.in_box_hi_indices = 47 95 11
          erf.box1.max_level = 1

There is also an option to specify the indices of the bounding box of the refined region in the index space of the coarser level, using
``in_box_lo_indices_crse`` and ``in_box_hi_indices_crse``.  This is useful when the user has a particular region in mind that they want to refine,
and they know the indices of that region on the coarser level but not on the finer level.  In this case, the code will automatically adjust the
indices to create a valid box at the finer level.

::

          amr.max_level = 1
          amr.ref_ratio = 2

          erf.refinement_indicators = box1

          erf.box1.in_box_lo_indices_crse = 16 32  4
          erf.box1.in_box_hi_indices_crse = 47 95 11
          erf.box1.max_level = 1


The lo_indices should be divisible by the refinement ratio, and the hi_indices should be one less than a number divisible by the refinement ratio.
There are no such requirements for the coarse level indices, since the code will adjust them as needed to create a valid box at the finer level.

.. _subsec:full-depth-refinement:

Refining the Full Depth of the Domain
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

It is very common to want a refined region that covers the full depth of the
domain, either because a physics package needs entire columns or simply because
there is no reason to limit the refinement vertically.  Rather than spelling out
the vertical extent, the user may specify **only the x and y values** for any of
the three forms of the box specification, in which case ERF fills in the vertical
extent with the full extent of the domain:

-  for ``in_box_lo`` / ``in_box_hi``, the vertical extent is set to
   ``geometry.prob_lo`` and ``geometry.prob_hi`` in z

-  for ``in_box_lo_indices`` / ``in_box_hi_indices``, it is set to the full range
   of cells in z in the domain at the level being created

-  for ``in_box_lo_indices_crse`` / ``in_box_hi_indices_crse``, it is set to the
   full range of cells in z in the domain at the next coarser level

So the first example above could equivalently have been written as

::

          amr.max_level = 1
          amr.ref_ratio = 2

          erf.refinement_indicators = box1 box2

          erf.box1.in_box_lo = 1200 1400
          erf.box1.in_box_hi = 3000 2400
          erf.box1.max_level = 1

          erf.box2.in_box_lo = 3200 3400
          erf.box2.in_box_hi = 4000 4000
          erf.box2.max_level = 1

if the domain runs from 0 to 2048 in z.  This form has the advantage that the
inputs file does not have to be edited if the vertical extent of the domain or
the number of cells in z is changed.  Each of ``in_box_lo`` and ``in_box_hi``
(and their index-space counterparts) should be given either two or three values,
and the lo and hi specifications for a given indicator must have the same number
of values.

``amr.refine_whole_domain_dir = 2`` achieves the same thing from the other end:
it makes every fine level span the full depth no matter how the boxes are
specified.  See :ref:`subsec:refine-whole-domain-dir`.

Some options **require** a refinement region that spans the full depth of the
domain.  The PBL models -- MYJ, MYNN2.5, MYNN-EDMF, YSU and MRF -- compute the
height of the boundary layer by working up each column, so every box must go from
the bottom of the domain to the top.  If a refinement box is specified that does
not, ERF prints a message telling the user how to correct the inputs file, then
aborts.  Using the two-value form above is the simplest way to guarantee this.
Similarly, the SHOC PBL model requires that no box be split in the vertical
direction; see :ref:`subsec:no-vertical-decomposition`.

A refined region that deliberately covers only part of the depth is common in
terrain runs; see :ref:`subsec:partial-depth-refinement`.

The two-value form applies to statically specified boxes.  For dynamically
created grids there is a separate, blunter mechanism based on the vertical
tagging buffer; see :ref:`subsec:dynamic-full-depth`.

If the vertical extent *is* given explicitly, note that the number of cells in the
z direction should be divisible by the refinement ratio in the vertical direction,
and that the specified indices are snapped outward to the nearest indices aligned
with the refinement ratio (a message is printed whenever this snapping changes the
box).

.. _subsec:partial-depth-refinement:

Refining Only Part of the Depth with Terrain
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A nested LES region rarely needs to be refined all the way to the model top, so a
refinement box whose vertical extent stops well below ``geometry.prob_hi`` in z is a
natural thing to want.  This is supported with terrain-fitted coordinates for both of the
initialization pathways that build a stratified base state:

-  ``erf.init_type = input_sounding``, with the terrain read from a text file via
   ``erf.terrain_file_name``; and

-  ``erf.init_type = WRFInput``, whether each level has its own wrfinput file or only
   level 0 does.

For example, with a domain 17500 m deep::

          amr.max_level      = 1
          amr.ref_ratio_vect = 3 3 1

          erf.refinement_indicators = box1
          erf.box1.max_level = 1
          erf.box1.in_box_lo =  70000.   90000.     0.
          erf.box1.in_box_hi = 110000.  150000.  6000.

Two things to watch, both specific to how the box is specified:

-  All three components must be given.  The two-value form described above fills the
   vertical extent with the full depth of the domain, which is the opposite of what is
   wanted here.

-  ``amr.refine_whole_domain_dir`` must not be set to 2, since that overrides the
   vertical extent of every refinement box and gives the full depth of the domain;
   see :ref:`subsec:refine-whole-domain-dir`.

-  The z values are located on the nominal (undeformed) vertical grid -- that is, on
   ``zlevels_stag`` -- and not on the terrain-following heights, so the box may not reach
   the height you expect.  This matters most with ``erf.init_type = WRFInput``, where the
   nominal grid is uniform while the heights the wrfinput file supplies are strongly
   compressed near the surface.  Check the box ERF reports
   (``Saving in 'boxes at level'``) against the ``z_phys`` field in the plotfile.

With ``erf.init_type = WRFInput``, if a file is given for the finer level then the box
must be contained in the region that file covers; ERF checks this and aborts with both
boxes printed if it is not.

The base state is built independently on each level, against that level's own heights,
and its vertical integration is causal upward -- so a level that stops partway up gets
exactly the base state it would have had if it had been refined to the model top.  The
integration is also carried on into the level's ghost cells above its top (and below its bottom)
that lie inside the domain: the state there is filled from the coarser level as a perturbation
from this base state, and over terrain the horizontal pressure gradient of the level's top cells
reaches into those ghost cells, so a base state there out of balance with the top cells would
drive a flow in an atmosphere at rest.  See :ref:`subsec:base-state-refined` for that, and
:ref:`sec:nested-wrfinput` for the wrfinput-specific details.

The restrictions are the same for both pathways: the PBL models and the column-integral
derived quantities need entire columns and cannot be used on a level whose grids do not
span the domain in z.  See :ref:`sec:nested-wrfinput`.

**Anelastic runs.**  A level that stops inside the domain in z has coarse/fine faces at its
top and bottom, and the anelastic projection treats them like its side faces: it applies no
correction through them, so the flux through them has to come from the coarse level and add up
to no net inflow.  On a terrain-fitted mesh the flux through a z-face is the contravariant
:math:`\Omega = \rho_0 w - \rho_0 u\, \partial z/\partial x - \rho_0 v\, \partial z/\partial y`.
ERF therefore

-  fills the horizontal momenta just below and above the level from the coarse level, since
   :math:`\Omega` on the level's lowest and highest faces reads them;

-  sets :math:`\Omega` on the level's top and bottom faces from the coarse level's
   :math:`\Omega`, interpolated so the fine faces over each coarse face average to it, both in
   the projection and in the fine-level fills the time step uses, so that theta and the other
   scalars are carried by the same face fluxes the projection balanced (the coarse
   :math:`\rho w` alone would leave the net inflow in the level as a uniform divergence);

-  passes ``gmres_fft`` only the level's own layers of :math:`\Delta z` for its preconditioner.

All three terrain solvers (``erf.terrain_poisson_solver``) run such a level.  The wall distance
``erf.wall_dist_type = terrain_height`` takes the ground heights a level does not hold from the
coarser level.  With one-way coupling this is all the level needs; two-way coupling of such a
level over terrain has not been tested yet.

**Pseudo-incompressible runs** treat these faces the same way.  The projection there works on
:math:`\beta\,\rho u` rather than :math:`\rho_0 u`, so the horizontal momenta outside the level and
the coarse :math:`\Omega` come in the :math:`\rho u` scaling of the level's own momenta, and are
multiplied by the level's :math:`\beta` with them, as on the side faces.

**Compressible runs** over terrain set the :math:`\rho w` on these faces the same way in the
fine-level fills, where the level is not refined in z: from the coarse :math:`\Omega`, with the
horizontal momenta just outside the level from the coarse level.  The fine faces over a coarse
face lie over different slopes, so the interpolated coarse :math:`\rho w` would give them fluxes
that do not average to the coarse :math:`\Omega`.  A level refined in z takes the interpolated
:math:`\rho w`.

.. _subsec:moving-boxes:

Moving Refinement Regions
~~~~~~~~~~~~~~~~~~~~~~~~~

We can also adapt this static refinement paradigm to specify rectangular regions whose locations
are a prescribed function of time.   Following the WRF paradigm for moving nested grids, we specify
motion in terms of the speed of the grid in separate time intervals.  Modifying the first example above,
we could have the following, where the first box would be static but the second box would change in time.
In particular, the box would move east at 1 m/s for the first 10 minutes, be at rest from 10 minutes to 20 minutes,
then move north at 1 m/2 from 20 minutes to 80 minutes after the start time.

::

          amr.max_level = 1
          amr.ref_ratio = 2

          erf.refinement_indicators = box1 box2

          erf.box1.in_box_lo = 1200 1400 0
          erf.box1.in_box_hi = 3000 2400 2048
          erf.box1.max_level = 1

          erf.box2.in_box_lo = 3200 3400 0
          erf.box2.in_box_hi = 4000 4000 2048
          erf.box2.max_level = 1
          erf.box2.move_start_time = 0.   1200.
          erf.box2.move_stop_time  = 600. 4800.
          erf.box2.move_speed_x    = 1. 0.
          erf.box2.move_speed_y    = 0. 1.

Dynamic Mesh Refinement
-----------------------

Dynamically created tagging functions are based on runtime data specified in the inputs file.
These dynamically generated functions test on either state variables or quantities derived
from them; the fields available are listed under ``erf.<indicator>.field_name`` in :ref:`inputs-regridding`.
(We note that static refinement can also be achieved by using the refinement criteria as specified below
but setting ``erf.regrid_int`` to a number greater than the total number of steps that will be taken.
A wrfinput or met_em nest that starts after the run regrids from level 0 when it starts, whatever
``erf.regrid_int`` is, so such a run does not keep its grids fixed; see :ref:`sec:nested-wrfinput`.)

Available tests include

-  ``value_greater``: :math:`field >= threshold`

-  ``value_less``: :math:`field <= threshold`

-  ``adjacent_difference_greater``: :math:`max( | \text{difference from each of the six face neighbors} | ) >= threshold`.
   A neighbor across a periodic boundary is the periodic image.  Which other neighbors count depends on the field:

   -  ``density``, the moisture species, ``qt``, ``u``, ``v``, ``w``, ``omega`` and ``terrain_blanking``
      have ghost cells filled from the boundary conditions and the coarser level, so a cell on a
      non-periodic domain face is compared with the boundary value, and a cell on the boundary with a
      coarser level with the value interpolated from it.
   -  The other fields are computed only on the cells of the level, so such a cell is compared only with
      its neighbors on the same level.  A jump against a boundary value is then not seen by this test;
      use ``value_greater`` or ``value_less`` to refine there.

   Either way the tags do not depend on how the level is divided into boxes.

This example adds three user-named criteria –
hi\_rho: cells with density greater than 1 on level 0, and greater than 2 on level 1 and higher;
lo\_theta: cells with theta less than 300 that are inside the region ((.25,.25,.25)(.75,.75,.75));
and adv_diff: cells having a difference in the scalar of 0.01 or more from that of any immediate neighbor.
The first will trigger up to AMR level 3, the second only to level 1, and the third to level 2.
The third will be active only when the problem time is between 0.001 and 0.002 seconds.

Note that density is the name of a state variable, whereas theta and scalar are the names of derived variables,
computed by dividing the state variables rhotheta and rhoadv_0, respectively, by density.

::

          erf.refinement_indicators = hi_rho lo_theta advdiff

          erf.hi_rho.max_level = 3
          erf.hi_rho.value_greater = 1. 2.
          erf.hi_rho.field_name = density

          erf.lo_theta.max_level = 1
          erf.lo_theta.value_less = 300
          erf.lo_theta.field_name = theta
          erf.lo_theta.in_box_lo = .25 .25 .25
          erf.lo_theta.in_box_hi = .75 .75 .75

          erf.advdiff.max_level = 2
          erf.advdiff.adjacent_difference_greater = 0.01
          erf.advdiff.field_name = scalar
          erf.advdiff.start_time = 0.001
          erf.advdiff.end_time = 0.002

When a field-based indicator is given ``in_box_lo`` / ``in_box_hi``, as ``lo_theta`` is above,
the box restricts where the indicator may tag: a cell is tagged only if its center lies inside
the box.  The horizontal position of the center is compared with the box's x and y extent, and its
height with the box's z extent, where the height is chosen by ``erf.<indicator>.box_z_coordinate``:

-  ``above_ground`` (the default): the height of the cell center above the ground under it, that is
   the cell-center height ``z_phys_cc`` less the height of the bottom face of its column.  Over
   terrain the region tagged then follows the terrain, a fixed distance above it.  A column on a
   refined level whose grid does not reach the surface takes the ground of the coarser column it
   lies in.  The ground is the bottom of the mesh, so with ``erf.terrain_type = ImmersedForcing``
   or ``EB``, where the terrain is immersed in a mesh with a flat bottom, it would not follow the
   terrain; a box with a z extent must then use ``physical``, and setup aborts otherwise.

-  ``physical``: the cell-center height ``z_phys_cc`` itself, which follows any grid stretching but
   not the terrain, so that the region tagged lies between two fixed heights.

Without terrain, and with ``geometry.prob_lo`` at zero in z, the two are the same.  With only two
values (x and y) in ``in_box_lo`` / ``in_box_hi`` the region is unrestricted in z.  Such a box is
only a restriction, so unlike a box given without a field test it is not itself a refined region,
and it may move with ``move_speed_x``, ``move_speed_y``, ``move_start_time`` and ``move_stop_time``
as the boxes of :ref:`subsec:moving-boxes` do.  It must be given in physical coordinates, not by
indices.  Since it is not a refined region, it does not place or crop a nest read from
``erf.nc_init_file_<lev>`` with ``erf.init_type = WRFInput`` or ``Metgrid``.  Such a level is the
region of its nest, given by the file or cropped by an indicator without a field test, and no
indicator that tests a field refines it; setup prints a warning for each such indicator and level.

Combining Several Conditions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An indicator may test several fields at once.  Each condition is named in
``erf.<indicator>.conditions`` and is given, under ``erf.<indicator>.<condition>``, by a
``field_name`` and one of ``value_greater``, ``value_less`` or ``adjacent_difference_greater``
(each again with one value per level if desired).  By default a cell is tagged only where every
condition holds; ``erf.<indicator>.combine = or`` instead tags it where any one of them does.
The options that apply to the indicator as a whole -- ``max_level``, ``start_time``, ``end_time``
and the box -- are given for the indicator itself.

When ``hurricane_tracker`` is among the indicators, a ``velmag`` field tags cells directly through
the hurricane tracker, so neither the other conditions nor a box would apply to it.  An indicator
that tests ``velmag`` then, and ``hurricane_tracker`` itself, must give a single ``field_name``
and ``value_greater``, with no ``conditions`` and no box; setup aborts otherwise.

This example refines, up to level 2, the cloudy updrafts between 500 m and 3 km above the ground in
part of the domain: the cells there whose cloud water mixing ratio is at least ``1.e-5`` *and* whose
vertical velocity is at least 2 m/s.

::

          erf.refinement_indicators = cloudy_updraft

          erf.cloudy_updraft.max_level  = 2
          erf.cloudy_updraft.conditions = cloudy rising
          erf.cloudy_updraft.combine    = and

          erf.cloudy_updraft.cloudy.field_name    = qc
          erf.cloudy_updraft.cloudy.value_greater = 1.e-5

          erf.cloudy_updraft.rising.field_name    = w
          erf.cloudy_updraft.rising.value_greater = 2.0

          erf.cloudy_updraft.in_box_lo = 10000. 10000.  500.
          erf.cloudy_updraft.in_box_hi = 50000. 50000. 3000.

.. _subsec:dynamic-full-depth:

Full-Depth Refinement with Dynamic Tagging
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Note that when ``in_box_lo`` / ``in_box_hi`` are combined with a field-based
criterion, as in ``lo_theta`` above, the box only restricts the region in which
cells may be tagged; it does not force the resulting fine grids to fill that
region, and since the grids are rectangular in index space they may extend
somewhat beyond its physical heights over terrain.  Left to itself, the vertical extent of a dynamically created grid simply
follows the cells that satisfy the criterion.

The full depth of the domain can nonetheless be enforced, and the simplest way to
do so is ``amr.refine_whole_domain_dir = 2``, which makes the fine grids span the
domain in z wherever the criterion fires; see
:ref:`subsec:refine-whole-domain-dir`.

.. _subsec:refine-whole-domain-dir:

Refining the Whole Domain in One Direction
------------------------------------------

The mechanisms above shape the refined region one indicator at a time.  There is
also a single switch, ``amr.refine_whole_domain_dir``, which requires *every*
level greater than 0 to cover the entire domain in one coordinate direction, no
matter where the cells are tagged.  It takes the index of that direction -- 0 for
x, 1 for y, 2 for z -- and defaults to -1, which disables it.  The setting of
interest to almost every ERF workflow is

::

          amr.refine_whole_domain_dir = 2

With this set, tagging a cell behaves as if the entire column of cells through it
had been tagged, so the finer level runs from the bottom of the domain to the top
wherever it appears.  This holds for both ways of tagging:

-  with a **static** refinement box, the box still selects the region in x and y,
   but its vertical extent no longer matters -- the fine grids span the full depth
   even if ``in_box_lo`` / ``in_box_hi`` asked for only part of it;

-  with **dynamic** tagging, the fine grids span the full depth wherever the
   criterion fires, with no need to know in advance where that will be.

Because the clustering is then carried out in one fewer dimension,
``amr.grid_eff`` refers to the fraction of tagged cells in the plane
perpendicular to that direction -- here, the fraction of tagged columns in the
x-y plane.

If splitting in z is allowed -- that is, if ``amr.no_box_split_dir`` is set to
-1 rather than left at its ERF default of 2, which ERF permits only when no level
uses implicit acoustic substepping -- then the region covering the
domain in z may still be *chopped* in z into several boxes by
``amr.max_grid_size_z`` and ``amr.refine_grid_layout_z``: their union always
covers the full depth, but an individual box then does not.  With the ERF
defaults for those parameters (see :ref:`subsec:no-vertical-decomposition`) no
such chopping occurs, so each box by itself reaches from the bottom of the
domain to the top, which is what the PBL models and the column-integral
diagnostics require.

A few things to know:

-  The option applies only to levels greater than 0, i.e. the levels created by
   tagging; level 0 covers the domain in all three directions in any case.

-  It is a global setting: it applies to every refinement indicator and every
   level, so it cannot give one nest the full depth and another only part of it.
   In particular, do not set it when a partial-depth nest is wanted (see
   :ref:`subsec:partial-depth-refinement`).

-  The check that aborts when a PBL model is used with a refinement box that does
   not span the domain in z (see :ref:`subsec:full-depth-refinement`) tests the
   box as specified in the inputs file, and does not know that
   ``amr.refine_whole_domain_dir`` would have extended the grids.  For the same
   reason, initialization of a nest from a wrfinput file fills the box registered
   by the indicator (the one ERF echoes as ``Saving in 'boxes at level'``), not
   the grids that tagging finally produced.  In both cases the box itself should
   still be given the full depth, which the two-value form of
   :ref:`subsec:full-depth-refinement` does automatically.

-  On each level, the number of cells in that direction must be divisible by the
   next finer level's ``amr.blocking_factor`` in that direction divided by the
   refinement ratio, since that is the factor by which the tags are coarsened
   before they are clustered.  The ERF default ``amr.blocking_factor`` of 1 makes
   this automatic; AMReX otherwise aborts with ``Domain size not divisible by
   blocking_factor/ref_ratio in refine_whole_domain_dir``.

-  The option is not supported in builds that use bittree.
