.. _sec:TurbulenceModeling:

Turbulence Modeling
===================

The turbulence a mesh does not resolve is represented by one of three kinds of model, each
selected by its own input and each settable per level:

* ``erf.les_type`` -- a large-eddy simulation (LES) closure for the subgrid-scale turbulence
  (``Smagorinsky``, ``Smagorinsky2D`` or ``Deardorff``), or ``None``, which with no PBL or RANS
  closure is a direct numerical simulation (DNS) if the mesh resolves the flow
  (:ref:`DNSvsLES`).
* ``erf.rans_type`` -- a Reynolds-averaged (RANS) closure, ``kEqn``, a one-equation model for the
  turbulent kinetic energy (:ref:`RANS`).
* ``erf.pbl_type`` -- a planetary boundary layer (PBL) scheme, which parameterizes the vertical
  mixing by the boundary-layer turbulence on a mesoscale mesh: ``MYJ``, ``MYNN25``, ``MYNNEDMF``,
  ``YSU``, ``MRF`` or ``NATIVE_SHOC`` (:ref:`PBLschemes`).

They combine as follows:

* LES and RANS closures cannot be used together.
* A PBL scheme may be combined with an LES closure: the PBL scheme then gives the vertical
  transport and the LES closure the horizontal.  With Smagorinsky the 2-D formulation
  (``Smagorinsky2D``) must be used, and Deardorff cannot be combined with a PBL scheme.
* The k-equation RANS closure cannot be combined with the PBL schemes that also carry the
  turbulent kinetic energy (MYJ, MYNN2.5, MYNN-EDMF and SHOC).
* MYNN2.5, MYNN-EDMF, YSU, MRF and SHOC need a surface layer at the bottom boundary
  (``zlo.type = "surface_layer"``).

The inputs are listed in :ref:`Inputs <sec:Inputs>`.

.. toctree::
   :maxdepth: 1

   DNSvsLES
   RANS
   PBLschemes
