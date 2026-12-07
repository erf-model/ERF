
 .. role:: cpp(code)
    :language: c++

.. _subsec:LinearSolvers:

Linear Solvers
==============

Evolving the anelastic or pseudo-incompressible equation set requires solution of a Poisson equation in which we solve for the update to the perturbational pressure at cell centers;
the projection that solves it is how these equation sets get their pressure and pressure gradient.
ERF uses several solver options available through AMReX: geometric multigrid, Fast Fourier Transforms (FFTs) and preconditioned GMRES.
For anelastic simulations without terrain-fitted coordinates or grid stretching, one of the FFT options is generally the fastest solver,
followed by multigrid.  Because a pseudo-incompressible level lets the density vary, its Poisson equation has a
variable coefficient and never uses the constant-coefficient FFT or multigrid solvers; see
:ref:`PseudoIncompressibleEquations` for the solvers it uses.  We note that the multigrid solver has the option to "ignore" a coordinate direction
if the domain is only one cell wide in that direction; this allows for efficient solution of effectively 2D problems.
Multigrid can also be used when the union of grids at a level is not in itself rectangular (except on terrain-fitted meshes); the FFT solvers do not work in that general case.
A refined level is solved region by region, a region being a set of connected patches.  Patches that
meet across a periodic boundary (a refined feature that the flow carries out of one side of the domain
and back in at the other, say) are one region: on a flat mesh it is solved with multigrid on the
level's periodic geometry, so the correction crosses the boundary.  On a terrain-fitted mesh such a
level stops the run.

When the cells of a level are anisotropic (a cell size at least 1.5 times the smallest one, as on a coarse flat grid,
with immersed forcing, or on a level refined with ``amr.ref_ratio_vect = 2 2 1``), the multigrid solver on a
constant-:math:`\Delta z` mesh coarsens each direction on its own: a direction whose cells are already the
longest is not coarsened until the others catch up, so the coarse multigrid levels have nearly isotropic cells.
Coarsening all directions together would keep the anisotropy on every multigrid level, and at an aspect ratio of
4 or more the V-cycle then fails to converge.  Coarsening stops at the level where a direction that cannot be
coarsened any further (because the domain or the grids are too narrow in it) has become the short one; the
bottom solver handles the rest.  Levels with isotropic cells are coarsened as before.

For simulations using grid stretching in the vertical but a flat lower boundary, we must use the hybrid FFT solver in which
we perform 2D transforms only in the lateral directions and couple the solution in the vertical direction with a tridiagonal solve.
Because the vertical solve is tridiagonal, the z direction must not be periodic: a projection on a stretched mesh that is
periodic in z stops with an error, unless it has nothing to remove (for example a uniform flow), in which case the solve is skipped.
In both these cases we use a 7-point stencil.

To solve the Poisson equation using terrain-fitted coordinates with general terrain,
we rely by default on the FFT-preconditioned GMRES solver since the stencil effectively has variable coefficients and requires 19 points.
AMReX's ``MLTerrainPoisson`` multigrid solver can be used instead (see :ref:`subsec:TerrainMLMG`).

.. note::

   The FFT solver / preconditioner can only be used when the union of grids at a level is itself rectangular.

.. _subsec:TerrainNeumannFaces:

Neumann faces on terrain-fitted meshes
--------------------------------------

On a terrain-fitted mesh the operator that FFT-preconditioned GMRES applies is a sum of
face fluxes divided by the Jacobian :math:`J = h_\zeta` of the cell,

.. math::

   (A\phi)_{i,j,k} = \frac{1}{J_{i,j,k}} \left[
       \frac{(a_x F_x)_{i+\frac12} - (a_x F_x)_{i-\frac12}}{\Delta x}
     + \frac{(a_y F_y)_{j+\frac12} - (a_y F_y)_{j-\frac12}}{\Delta y}
     + \frac{(a_z F_z)_{k+\frac12} - (a_z F_z)_{k-\frac12}}{\Delta \zeta} \right],

where :math:`a_x, a_y, a_z` are the face areas and the flux through an :math:`x`-face is the
horizontal gradient at constant height,

.. math::

   F_x = \frac{\partial \phi}{\partial \xi} - \frac{h_\xi}{h_\zeta} \frac{\partial \phi}{\partial \zeta},

with :math:`h_\xi` the slope of the coordinate surface (likewise :math:`F_y`; :math:`F_z`
holds both cross terms).

Some faces of the region being solved must not let any correction through: on a refined
level the coarse/fine faces, where the fine level takes the normal momentum from the level
below, and on any level the faces of the domain that are neither periodic nor Dirichlet
(``Outflow`` or ``Open``).  Those include walls, inflow, ``InflowOutflow``, ``HO_Outflow``
and symmetry faces, and, when real-data boundary conditions are used, every lateral face.
These are the Neumann faces.  ERF copies the solution into the ghost cell across a lateral
Neumann face (an even mirror; below the bottom and above a Neumann top of the region the
ghost is extrapolated instead, see :ref:`subsec:TerrainGround` and
:ref:`subsec:TerrainStretchedTopSide`).  The mirror makes the first term of :math:`F_x` vanish
there, but not the second wherever the terrain slopes and :math:`\phi` varies in the vertical,
so on its own the ghost cell lets flux cross the face.

This matters because the problem on such a region is singular.  ERF makes it solvable by
removing the :math:`J`-weighted mean of the right-hand side, :math:`J` being the left null
vector of the operator.  Summing :math:`J A\phi` over the region, the interior fluxes cancel
in pairs and only the fluxes through the region's faces remain, so the mean removal is
right only if those are zero for every :math:`\phi`.  With the mirror alone they are not:
the system has no solution, GMRES leaves a large divergence after the solve, and a refined
level over sloping terrain drifts.  ERF used that operator before erf-model/ERF#4279.  The
operator now sets the whole flux through every Neumann face to zero, so the sum vanishes and
the solve converges to its tolerance; the projection then leaves the normal momentum on those
faces unchanged.

With map factors other than one (real-data runs on a map projection), the divergence that
ERF corrects carries :math:`m_x m_y`, and so does the change the map-factor scaled fluxes make
to it; ERF therefore solves :math:`A\phi = \text{rhs} / (m_x m_y)`, and on a singular problem
first removes the mean of the right-hand side weighted by :math:`J / (m_x m_y)` (its
solvability condition).  With map factors of one both steps leave the right-hand side as it is.

Results differ from ERF before erf-model/ERF#4279 only where the coordinate surfaces slope
across a Neumann face, at any height (the ground is one of them; a smoothed mesh can slope
aloft over flat ground).  Periodic faces and Dirichlet (``Outflow`` or ``Open``) faces are
treated as before, and so are symmetry faces, where ERF mirrors the mesh too, so that the
surfaces are flat across the face.  Where the surfaces are flat across every Neumann face the
results are the same bit for bit.  The top of the domain is a Neumann face when it is a wall
(``SlipWall`` or ``NoSlipWall``): the usual terrain-following meshes flatten the coordinate
surfaces to the top, so nothing changes there, but a mesh whose top surface is not flat (for
example one read from a real-data file) changes there too.  Flat terrain does not use
this operator at all: ERF treats the mesh as stretched and solves with the hybrid FFT
solver, which this does not change.

.. _subsec:TerrainGround:

The ground on terrain-fitted meshes
-----------------------------------

The flux through the ground is zero, and ERF sets it to zero in the operator, so the ghost
cell below the ground does not enter :math:`F_z` there.  It does enter :math:`F_x` and
:math:`F_y` in the first row of cells: their cross term averages
:math:`\partial \phi / \partial \zeta` over the cell edges above and below the cell center,
and the lower edge lies on the ground and uses the ghost cell.  Zero normal flux through a
sloping ground means

.. math::

   \frac{1}{h_\zeta} \frac{\partial \phi}{\partial \zeta}
     = \frac{h_\xi}{1 + h_\xi^2} \frac{\partial \phi}{\partial \xi}

there (in two dimensions), which is not zero where the ground slopes.  So the gradient at
constant height next to the ground is
:math:`F_x = \frac{1}{1 + h_\xi^2} \frac{\partial \phi}{\partial \xi}`.

ERF fills the ghost cell below the ground by linear extrapolation from the two cells above
it, so the lower edge keeps the vertical difference of the cells above.  The bottom of a
refined region that starts above the ground is a Neumann face (see above) and is treated the
same way.  A region one cell tall keeps an even mirror there.

Before erf-model/ERF#5507 the ghost cell was an even mirror.  That makes the lower-edge
difference zero and drops half of the cross term in the first row, which adds
:math:`\frac{h_\xi^2}{2 (1 + h_\xi^2)} \frac{\partial \phi}{\partial \xi}` to :math:`F_x`.
Relative to :math:`F_x` the error is :math:`h_\xi^2 / 2`: 5 % on a 17° slope, 20 % on 32° and
76 % on 51°.  On a 51° ridge with the anelastic solver, this error in the first-row pressure
gradient drove a jet along the lee slope that grew until the run stopped; with the
extrapolation the flow separates behind the crest and the run stays bounded.  Where the ground
is flat everywhere the cross term is zero and results are the same bit for bit; any slope
changes the solution everywhere, since the solve is global.

The three solvers of ``erf.terrain_poisson_solver`` treat the ground the same way:
``mlmg`` and ``gmres_mlmg`` take it from ``amrex::MLTerrainPoisson`` (`AMReX-Codes/amrex#6335 <https://github.com/AMReX-Codes/amrex/pull/6335>`_).

.. _subsec:TerrainStretchedTopSide:

Stretched meshes, the top face and the side faces
-------------------------------------------------

Three more places follow from the same zero-flux condition (erf-model/ERF#5522).  The three
solvers treat them the same way; ``mlmg`` and ``gmres_mlmg`` take them from
``amrex::MLTerrainPoisson`` (`AMReX-Codes/amrex#6339 <https://github.com/AMReX-Codes/amrex/pull/6339>`_).

**A mesh stretched in the vertical.**  With the extrapolated ghost cell, the cross term on
the ground edge is the difference of the first two cells, :math:`\phi_1 - \phi_0`.  ERF
divides it by the distance between the centers of those two cells,

.. math::

   \left. \frac{1}{h_\zeta} \frac{\partial \phi}{\partial \zeta} \right|_{\text{ground edge}}
     \approx \frac{\phi_1 - \phi_0}{\tfrac{1}{2} (\Delta z_0 + \Delta z_1)},

where :math:`\Delta z_0` and :math:`\Delta z_1` are the heights of the first and second
cell.  Before erf-model/ERF#5522 it was divided by :math:`\Delta z_0` at the ground (at the
bottom of a refined region above the ground, FFT-GMRES used the layer below instead,
:math:`\tfrac{1}{2} (\Delta z_{-1} + \Delta z_0)`, and MLMG used :math:`\Delta z_0`).  With
:math:`r = \Delta z_1 / \Delta z_0` that made the term too large by the factor
:math:`(1 + r)/2`, an error in :math:`F_x` of
:math:`\frac{(r - 1)\, h_\xi^2}{4 (1 + h_\xi^2)} \frac{\partial \phi}{\partial \xi}`:
1.5 % of the gradient at :math:`r = 1.1` on a 51° slope and 4.5 % at :math:`r = 1.3`.  This
part of the error does not shrink when the mesh is refined at a fixed ratio; with the
distance between the centers the first-row gradient converges at first order.  In a column
whose first two cells have the same height the two are the same.  Columns differ where the
levels are stretched (``erf.grid_stretching_ratio``, ``erf.initial_dz``,
``erf.terrain_z_levels``) and, over terrain, where the mesh is smoothed
(``erf.terrain_smoothing`` 1 or 2).

**The top face.**  A wall top (``SlipWall`` or ``NoSlipWall``), and the top of a refined
region that stops below the model top, is a Neumann face like the ground, upside down.  ERF
extrapolates the ghost cell above it in the same way, and takes the cross term on the top
edge from the two cells below.  Before erf-model/ERF#5522 the ghost cell there was an even
mirror, with the error of the ground before erf-model/ERF#5507 wherever the coordinate
surfaces slope at that face.  They do not slope at the top of the usual terrain-following
meshes, so a wall top there gives the same results bit for bit.  They do slope at the top of
a refined region part-way up the column over terrain, and at the top of a mesh whose top
surface is not flat.  An ``Outflow`` or ``Open`` top is a Dirichlet face and keeps its
sign change.  A region one cell tall keeps the mirror at both ends.

**The side faces.**  The flux through a :math:`z`-face holds the gradient at constant height
on the :math:`x`- and :math:`y`-faces either side of the cell column,

.. math::

   F_z = \frac{1}{h_\zeta} \frac{\partial \phi}{\partial \zeta}
         - h_\xi \, \overline{F_x} - h_\eta \, \overline{F_y},

where the bar is the average over the two faces.  On a lateral Neumann face (a wall or
inflow face of the domain, or a coarse/fine face of a refined level) :math:`F_x` is zero as
a whole, so that face adds nothing to the average.  Before erf-model/ERF#5522 the mirrored
ghost cell made only :math:`\partial \phi / \partial \xi` zero there and left the cross
term, an error of about :math:`\frac{h_\xi^2}{2} \frac{1}{h_\zeta}
\frac{\partial \phi}{\partial \zeta}` in :math:`F_z` of the cells next to the face.
Nothing changes where the coordinate surfaces are flat across the face.

.. _subsec:TerrainMLMG:

Multigrid on terrain-fitted meshes
----------------------------------

``erf.terrain_poisson_solver`` chooses the solver for the projection on a terrain-fitted mesh
(the anelastic or pseudo-incompressible projection every step, and the projection of the initial velocity):

- ``gmres_fft`` (default): GMRES applying ERF's own terrain operator, preconditioned by the
  hybrid FFT solver of the flat stretched mesh.  It needs the FFT build.
- ``mlmg``: ``amrex::MLTerrainPoisson`` solved by geometric multigrid.  The operator is the same
  stencil, with zero flux through every Neumann face, as ERF's own operator has.  The
  multigrid coarsens only in the horizontal and solves each column exactly, the usual
  treatment of cells much thinner than they are wide.  It needs no FFT.
- ``gmres_mlmg``: GMRES with that multigrid as its preconditioner.

ERF hands the operator its own metric terms (face areas, :math:`J` and the node heights) and
takes its face fluxes back for the momentum correction, so the three solvers solve the same
equations and agree to the solver tolerance.  As for the FFT solver, each level is solved on
its own region, whose boxes must make a rectangle; the faces of a refined level's region are
Neumann faces.  A region one cell wide in a periodic :math:`x` or :math:`y` direction is solved
as two-dimensional; one cell wide between non-periodic faces, it keeps all three directions,
since the faces and the terrain across the cell still contribute there.
A refined region that reaches only one end of a periodic direction is solved with a Neumann
face there by ``mlmg`` and ``gmres_mlmg`` (coarse cells lie across it); the FFT preconditioner
of ``gmres_fft`` does not accept that mix of boundary conditions and stops.  A refined level
whose patches meet across a periodic boundary stops the run on a terrain-fitted mesh, with any
of the three solvers, since none can solve such a region as one.

``erf.poisson_reltol`` and ``erf.poisson_abstol`` do not measure the same thing for the three
solvers.  ``mlmg`` stops on the largest value of :math:`J` times the residual of the
right-hand side :math:`\text{div}/(m_x m_y)`; the two GMRES options stop on the 2-norm of the
residual summed over all cells, :math:`J`-scaled for ``gmres_mlmg`` and not for
``gmres_fft``.  At the same tolerances ``mlmg`` therefore leaves more divergence, about ten
times more on the test hill and on Askervein, and more again where :math:`J` is small (thin
cells near the ground: a 2.5 m first cell on a 24 m computational layer gives
:math:`J \approx 0.1`).  Tighten the tolerances for ``mlmg`` when that matters.

``mlmg`` and ``gmres_mlmg`` make at most 100 iterations per solve, ``gmres_fft`` at most 2000
(AMReX's default).  When a solve does not reach its tolerance, ``mlmg`` stops the run, while
``gmres_fft`` and ``gmres_mlmg`` continue with the last iterate; the divergence printed after
each solve (``erf.mg_v = 1``) shows how far it got.

The option applies only where ERF solves with its terrain operator.  A flat or stretched
mesh, including a ``StaticFittedMesh`` whose terrain ERF finds to be flat and treats as
stretched, is solved with the hybrid FFT solver and still needs the FFT build.

``MLTerrainPoisson`` came into AMReX with AMReX-Codes/amrex#6030, and the flux routine ERF
uses with AMReX-Codes/amrex#6068.  ERF always compiles this solver, so ERF now needs
AMReX ``26.10-67`` (commit 6e4e0f9af) or later (its AMReX submodule carries a later one); a build against an
older external AMReX does not compile, whatever the option is set to.  The ground treatment of
:ref:`subsec:TerrainGround` comes to ``mlmg`` and ``gmres_mlmg`` with
`AMReX-Codes/amrex#6335 <https://github.com/AMReX-Codes/amrex/pull/6335>`_.  An external AMReX
without it still compiles, but ``mlmg`` and ``gmres_mlmg`` then keep the mirrored ground and
no longer match ``gmres_fft`` on a sloping ground.  The same holds for the treatment of
:ref:`subsec:TerrainStretchedTopSide`, which comes with `AMReX-Codes/amrex#6339 <https://github.com/AMReX-Codes/amrex/pull/6339>`_.
