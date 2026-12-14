.. _sec:HITAnelastic:

Homogeneous Isotropic Turbulence (anelastic)
============================================

The ``hit_anelastic`` problem sets up a decaying Taylor-Green vortex or forced, stationary
homogeneous isotropic turbulence (HIT) in a triply periodic cube, solved with the anelastic
equations.  It is selected with

::

   erf.prob_name = "hit_anelastic"
   prob.case_type = "forced_hit"   # or "tgv" (the default)

An example deck for a :math:`96^3` forced case is
``Exec/CanonicalTests/HIT_Anelastic/inputs_forced_hit_anelastic``, and the ctest
``AnelasticHIT_CustomForcing`` runs a :math:`16^3` version of it.

Requirements
------------

The problem stops at initialization unless

* the domain is a cube (equal :math:`x`, :math:`y` and :math:`z` extents) and periodic in all three
  directions (``geometry.is_periodic = 1 1 1``): the patterns below use the single wavenumber
  :math:`k_0 = 2\pi/L`;
* ``erf.compressibility_type = Anelastic`` on every level, ``erf.terrain_type = None`` and a
  uniform :math:`\Delta z` (no grid stretching), so that ERF treats the bottom and top
  :math:`z`-faces as periodic (see :doc:`BoundaryConditions`);
* ``erf.use_gravity = false``: a domain that is periodic in :math:`z` cannot hold a hydrostatic
  base state;
* a :math:`\theta` source in use (``erf.add_custom_rhotheta_forcing = true`` with
  ``prob.source_std_theta`` nonzero) also has ``erf.spatial_rhotheta_forcing`` and
  ``erf.custom_forcing_uses_primitive_vars`` true, and likewise a :math:`q_t` source
  (``erf.add_custom_moisture_forcing``, ``prob.source_std_qt``) has
  ``erf.spatial_moisture_forcing`` and ``erf.custom_forcing_uses_primitive_vars`` true.
  Otherwise the source would be applied as a single column or with the wrong units.

Each forcing is switched on by its ``erf`` flag: ``erf.add_custom_momentum_forcing`` for the
momentum, ``erf.add_custom_scalar_forcing`` for the passive scalar,
``erf.add_custom_rhotheta_forcing`` for :math:`\theta` and ``erf.add_custom_moisture_forcing``
for :math:`q_t`.  With a flag off, the corresponding ``prob`` amplitude is ignored.

The constant-power forcing averages over the whole level, so it also stops on a level whose grids
do not cover the domain.

Initial conditions
------------------

``tgv``: :math:`u = V_0 \sin x \cos y \cos z`, :math:`v = -V_0 \cos x \sin y \cos z`,
:math:`w = 0` (with :math:`x`, :math:`y`, :math:`z` scaled by :math:`k_0` and shifted by
``prob.phase_x``, ``prob.phase_y`` and ``prob.phase_z``), with sinusoidal perturbations of
:math:`\theta` and of the passive scalar.

``forced_hit``: a discretely divergence-free velocity, the discrete curl of a vector potential
with wavenumbers in :math:`[\sqrt{2}, 2]\,k_0`, plus a smaller part from wavenumbers in
:math:`[3, 4]\,k_0` that seeds the cascade.  :math:`\theta` and the scalar start from two
orthogonal, zero-mean large-scale modes; the scalar's mode is correlated with :math:`\theta`'s
by ``prob.corr_target``.

Forcing
-------

The momentum forcing is :math:`\rho\,\alpha\,\mathbf{f}_0` on the faces, where
:math:`\mathbf{f}_0` is the fixed, discretely divergence-free low-wavenumber pattern.  Every
Runge-Kutta stage sets :math:`\alpha = \varepsilon_{\rm target} / \langle \mathbf{u}\cdot
\mathbf{f}_0 \rangle`, so the forcing injects the power ``prob.eps_target`` per unit mass,
bounded by :math:`|\alpha| \le` ``prob.max_force_gain``.  If
:math:`\langle \mathbf{u}\cdot\mathbf{f}_0\rangle` is zero to roundoff, :math:`\alpha = 0.05`.

The scalar, :math:`\theta` and :math:`q_t` sources are fixed in time: zero-mean large-scale
patterns with standard deviations ``prob.source_std_scalar``, ``prob.source_std_theta`` and
``prob.source_std_qt``.  The scalar and :math:`q_t` patterns are correlated with
:math:`\theta`'s by ``prob.corr_target``.

Inputs
------

.. list-table::
   :header-rows: 1
   :widths: 28 52 20

   * - Parameter
     - Meaning
     - Default
   * - ``prob.case_type``
     - ``tgv`` or ``forced_hit``
     - ``tgv``
   * - ``prob.p_amb``
     - ambient pressure [Pa]
     - 98000
   * - ``prob.T_amb``
     - ambient temperature [K]
     - 288.15
   * - ``prob.rho_0``
     - base density [kg/m\ :sup:`3`]
     - :math:`p_{amb}/(R_d T_{amb})`
   * - ``prob.theta_0``
     - base potential temperature [K]
     - :math:`T_{amb} (p_0/p_{amb})^{R_d/c_p}`
   * - ``prob.V_0``
     - velocity amplitude [m/s]: the peak velocity for ``tgv``, the RMS of each component of the
       low-wavenumber part for ``forced_hit``
     - 0.25
   * - ``prob.high_k_init_frac``
     - amplitude of the higher-wavenumber part relative to the low one (``forced_hit``)
     - 0.35
   * - ``prob.theta_pert_amp``
     - amplitude of the initial :math:`\theta` perturbation [K]
     - 0.10
   * - ``prob.scalar_pert_amp``
     - amplitude of the initial scalar perturbation
     - 0.10
   * - ``prob.qv_mean``, ``prob.qc_mean``
     - initial mean :math:`q_v` and :math:`q_c` [kg/kg] (with a moisture model)
     - 0
   * - ``prob.qt_pert_amp``
     - amplitude of the initial :math:`q_v` perturbation [kg/kg] (with a moisture model)
     - 0
   * - ``prob.phase_x``, ``prob.phase_y``, ``prob.phase_z``
     - phase shifts of the Taylor-Green vortex [rad] (``tgv``)
     - 0
   * - ``prob.eps_target``
     - target mechanical power per unit mass [m\ :sup:`2`/s\ :sup:`3`] (``forced_hit``)
     - 3.2e-4
   * - ``prob.max_force_gain``
     - bound on :math:`|\alpha|`
     - 50
   * - ``prob.source_std_theta``
     - standard deviation of the :math:`\theta` source [K/s] (``forced_hit``)
     - 0
   * - ``prob.source_std_scalar``
     - standard deviation of the scalar source [1/s] (``forced_hit``)
     - 0
   * - ``prob.source_std_qt``
     - standard deviation of the :math:`q_t` source [kg/kg/s] (``forced_hit``)
     - 0
   * - ``prob.corr_target``
     - correlation of the scalar and :math:`q_t` patterns with :math:`\theta`'s, clipped to
       :math:`[-0.995, 0.995]`
     - 0.5
