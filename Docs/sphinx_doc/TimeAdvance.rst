
 .. role:: cpp(code)
    :language: c++

 .. _TimeAdvance:

Time Advance
============

Compressible Advance
---------------------

To advance the fully compressible solution in time, ERF uses a 3rd order Runge-Kutta method.
By default, acoustic substepping which solves the perturbational equations
implicitly in the vertical direction is used in each Runge-Kutta stage,
following the approach of `Klemp, Skamarock and Dudhia (2007)`_
However, there is a run-time option to turn off the substepping completely.

.. _`Klemp, Skamarock and Dudhia (2007)`: https://journals.ametsoc.org/view/journals/mwre/135/8/mwr3440.1.xml

Specifically, the 3rd order Runge-Kutta method solves

.. math::

  \frac{d \mathbf{S}}{dt} = f(\mathbf{S})

where :math:`\mathbf{S}` is the solution vector, in the following three steps:

.. math::

  \mathbf{S}^{*}   &=& \mathbf{S}^n + \frac{1}{3} \Delta t f(\mathbf{S}^n)

  \mathbf{S}^{**}  &=& \mathbf{S}^n + \frac{1}{2} \Delta t f(\mathbf{S}^{*})

  \mathbf{S}^{n+1} &=& \mathbf{S}^n +             \Delta t f(\mathbf{S}^{**})

.. _AnelasticTimeAdvance:

Anelastic and Pseudo-Incompressible Advance
-------------------------------------------

When solving the anelastic or pseudo-incompressible rather than fully compressible equations,
ERF supports a 2nd order Runge-Kutta method and the 2nd order midpoint method (both with no
substepping).  Both equation sets get their pressure from a projection at the end of each
stage rather than from an equation of state, so neither needs the acoustic substeps.
The midpoint method is the default; set ``erf.timestepping_type = RK2`` for the Runge-Kutta method.

The 2nd order Runge-Kutta method solves

.. math::

  \frac{d \mathbf{S}}{dt} = f(\mathbf{S})

where :math:`\mathbf{S}` is the solution vector, in the following two steps:

.. math::

  \mathbf{S}^{*}   &=& \mathbf{S}^n + \Delta t f(\mathbf{S}^n)

  \mathbf{S}^{n+1} &=& \mathbf{S}^n + \frac{\Delta t}{2} ( f(\mathbf{S}^{n}) + f(\mathbf{S}^{*}) )

The midpoint stages are given by:

.. math::

  \mathbf{S}^{*}   &=& \mathbf{S}^n + \frac{\Delta t}{2} f(\mathbf{S}^n)

  \mathbf{S}^{n+1} &=& \mathbf{S}^n + \Delta t f(\mathbf{S}^{*})

.. _ScalarAdvectionMomenta:

Momenta that Advect the Scalars
-------------------------------

In every Runge-Kutta stage the slow scalars (turbulent kinetic energy, moisture and passive
scalars) are advected with face momenta in the form :math:`a_x \rho u / m_{u,y}`,
:math:`a_y \rho v / m_{v,x}` and :math:`a_z \Omega / (m_x m_y)`, where
:math:`a_x, a_y, a_z` are the face areas, :math:`\Omega` is the momentum normal to the
coordinate surfaces (:math:`\rho w` without terrain), and with an embedded boundary the area
fractions are applied to the fluxes instead.  Which momenta these are depends on the
integrator:

- **Compressible, no substepping:** the momenta of the stage state :math:`\mathbf{S}^n`,
  :math:`\mathbf{S}^{*}` or :math:`\mathbf{S}^{**}`.  These are the momenta that advect
  :math:`\rho` and :math:`\rho \theta` in the same stage.
- **Compressible, with acoustic substepping:** the momenta of the stage state plus the
  average over the acoustic substeps of the perturbation momenta, with the vertical
  off-centering :math:`\beta_1, \beta_2` described below.  This is the mass flux that
  advances :math:`\rho` over the stage.
- **Anelastic or pseudo-incompressible, RK2:** :math:`(\rho \mathbf{u})^n` in the first stage and
  :math:`(\rho \mathbf{u})^{*}` in the second, the same momenta that advect
  :math:`\rho \theta`.  Each pairs a scalar with momenta from the same state, as the averaged
  update :math:`\frac{\Delta t}{2} ( f(\mathbf{S}^{n}) + f(\mathbf{S}^{*}) )` requires.
- **Anelastic or pseudo-incompressible, MidPoint:** :math:`(\rho \mathbf{u})^n` in the first (half) stage and
  :math:`(\rho \mathbf{u})^{*} = (\rho \mathbf{u})^{n+1/2}` in the second, again the same
  momenta that advect :math:`\rho \theta`.

In these cases the momenta are projected at the end of each stage.  At an anelastic level the
density is fixed, so the projected momenta at the start of the next stage or step are
divergence-free and a uniform scalar stays uniform.  A pseudo-incompressible level evolves the
density, as a compressible level does, so the projection makes
:math:`\beta \, \rho \mathbf{u}` divergence-free instead (see
:ref:`PseudoIncompressibleEquations`); a uniform mixing ratio stays uniform because it is
advected with the same mass fluxes as :math:`\rho`.
The pairing is the same with and without an embedded boundary.  With an embedded boundary the
state redistribution in the cut cells is added to this update as a change to the stage's
right-hand side, with the stage's weight (one half in the second RK2 stage), so the averaged RK2
update is kept (erf-model/ERF#4876).  Using the momenta from the end
of a stage instead, ahead of the scalar by about half a step, makes the scalars only first
order accurate in time when the wind varies (erf-model/ERF#4870).

.. _AcousticSubstep:

Acoustic Sub-stepping
---------------------

When solving the fully compressible equation set, by default we substep the acoustic modes within each Runge-Kutta stage.

Recall the equations in the following form,
here defining :math:`\mathbf{R}` for each equation to include all additional terms that contribute to the time evolution.

.. math::

  \frac{\partial \rho}{\partial t} &=& - \nabla \cdot (\rho \mathbf{u}) = R_\rho,

  \frac{\partial (\rho \mathbf{u})}{\partial t} &=& - \nabla \cdot (\rho \mathbf{u} \mathbf{u} + p^\prime I) + {\mathbf F}_\mathbf{u} = \mathbf{R}_\mathbf{u}

  \frac{\partial (\Theta)}{\partial t} &=& - \nabla \cdot (\mathbf{u} \Theta) + \rho \alpha_{T}\ \nabla^2 \theta = R_{\Theta},

  \frac{\partial (\rho C)}{\partial t} &=& - \nabla \cdot (\rho \mathbf{u} C) + \rho \alpha_{C}\ \nabla^2 C = R_{\rho C},

where we have defined :math:`\mathbf{U} = (U,V,W) = \rho \mathbf{u} = (\rho u, \rho v, \rho w)` , :math:`\Theta = \rho \theta` and
:math:`\mathbf{F}_\mathbf{U} = (F_U, F_V, F_W) = \rho^\prime \mathbf{g} + \nabla \cdot \tau + \mathbf{F}`

Using the relation :math:`\nabla p = \gamma R_d \pi \nabla \Theta,` where the Exner function :math:`\pi = (p/p_0)^\kappa` with :math:`\kappa = R_d / c_p,`
we can re-write the unapproximated momentum equations

.. math::

  \frac{\partial U}{\partial t} &=& - \nabla \cdot (\mathbf{u} U) - \gamma R_d \pi \frac{\partial \Theta^\prime}{\partial x} + F_u

  \frac{\partial V}{\partial t} &=& - \nabla \cdot (\mathbf{u} V) - \gamma R_d \pi \frac{\partial \Theta^\prime}{\partial y} + F_v

  \frac{\partial W}{\partial t} &=& - \nabla \cdot (\mathbf{u} W) - \gamma R_d \pi \frac{\partial \Theta^\prime}{\partial z}
                                                                              - g (\overline{\rho} \frac{\pi^\prime}{\overline{\pi}} - \rho^\prime) + F_w


We then define new perturbational quantities, e.g., :math:`\mathbf{U}^{\prime \prime} = \mathbf{U} - \mathbf{U}^t`
where :math:`\mathbf{U}^t` is the momentum at the most recent time reached by the "large" time step,
which could be :math:`t^{n}` or one of the intermediate Runge-Kutta steps.
Then the acoustic substepping evolves the equations in the form

.. math::

  U^{\prime \prime, \tau + \delta \tau} - U^{\prime \prime, \tau} &= \delta \tau \left(
              -\gamma R_d \pi^t \frac{\partial \Theta^{\prime \prime, \tau}}{\partial x} + R^t_U
              \right)

  V^{\prime \prime, \tau + \delta \tau} - V^{\prime \prime, \tau} &= \delta \tau \left(
              -\gamma R_d \pi^t \frac{\partial \Theta^{\prime \prime, \tau}}{\partial y} + R^t_V
              \right)

.. math::

  W^{\prime \prime, \tau + \delta \tau} - W^{\prime \prime, \tau} = \delta \tau \biggl(
          &-\gamma R_d \pi^t \frac{\partial (\beta_1 \Theta^{\prime \prime, \tau} +
                                              \beta_2 \Theta^{\prime \prime, \tau  + \delta \tau} ) }{\partial z} \\
          & - \frac{\gamma R_d^2}{c_v} \frac{\pi^t}{\Theta^t_m} \frac{\partial \Theta^t_m}{\partial z}
             (\beta_1 \Theta^{\prime \prime, \tau}  +
              \beta_2 \Theta^{\prime \prime, \tau + \delta \tau} ) \\
          & - g (\beta_1 \rho^{\prime \prime, \tau} + \beta_2 \rho^{\prime \prime, \tau + \delta \tau } ) \\
          & + R^t_W \biggr)

.. math::

  \Theta^{\prime \prime, \tau + \delta \tau} - \Theta^{\prime \prime, \tau} =  \delta \tau \left(
          -\frac{\partial (U^{\prime \prime, \tau + \delta \tau} \theta^t)}{\partial x}
          -\frac{\partial (V^{\prime \prime, \tau + \delta \tau} \theta^t)}{\partial y}
          -\frac{\partial \left(( \beta_1 W^{\prime \prime, \tau} + \beta_2 W^{\prime \prime, \tau + \delta \tau} ) \theta^t\right)}{\partial z} +  R^t_{\Theta}
          \right)

.. math::

  \rho^{\prime \prime, \tau + \delta \tau} - \rho^{\prime \prime, \tau} =  \delta \tau \left(
          - \frac{\partial U^{\prime \prime, \tau + \delta \tau }}{\partial x}
          - \frac{\partial V^{\prime \prime, \tau + \delta \tau }}{\partial y}
          - \frac{\partial (\beta_1 W^{\prime \prime, \tau} + \beta_2 W^{\prime \prime, \tau + \delta \tau})}{\partial z} +  R^t_{\rho}
            \right)

where :math:`\beta_1 = 0.5 (1 - \beta_s)` and :math:`\beta_2 = 0.5 (1 + \beta_s)`, and
:math:`\Theta_m = \Theta (1 + \frac{R_v}{R_d} q_v)` is the moist analog of :math:`\Theta`
which accounts for the contribution of water vapor to the pressure.

The second term in the :math:`W^{\prime \prime}` equation above arises from differentiating
:math:`p = R_d \pi \Theta_m` with respect to :math:`z`, retaining the variation of
:math:`\pi` as well as that of :math:`\Theta_m`.  Note that it is expressed entirely in terms of
quantities at the most recent large time step or Runge-Kutta stage; unlike the formulation in
equation (14) of `Klemp, Skamarock and Dudhia (2007)`_, it makes no reference to the
hydrostatically stratified base state :math:`(\overline{\rho}, \overline{\pi})`.  This is the
same choice made in the MPAS-A technical note, and yields coefficients for the double-prime
terms that are exactly those obtained from the acoustic equations written in terms of the full
variables rather than as perturbations from a specified reference sounding.

:math:`\beta_s` is the acoustic step off-centering coefficient.  When we do implicit substepping, we use
the typical WRF value of 0.1. This off-centering is intended to provide damping of both horizontally
and vertically propagating sound waves by biasing the time average toward the future time step.
This may be controlled with the ``erf.beta_s`` parameter.

Over steep terrain more off-centering may be needed.  With ``erf.use_variable_beta_s = true``,
:math:`\beta_s` is instead defined on each :math:`w`-face from the slopes of the coordinate
surface and the vertical acoustic Courant number there.  Rather than using the smallest
:math:`\beta_s` that is neutrally stable (amplification factor of exactly one), which leaves
marginal modes undamped, :math:`\beta_s` is chosen so that the maximum amplification factor
per substep is a target value :math:`\lambda`: just enough off-centering to damp every
mode, and no more, so that the dissipation added is the minimum consistent with stability.
:math:`\lambda` is set with ``erf.beta_s_lambda`` (default 0.98), which must lie in
:math:`[0.8, 1]`; :math:`\lambda = 1` gives neutral stability.
With

.. math::

   \sigma^2 = h_\xi^2 + h_\eta^2, \qquad
   b = \frac{\sigma^2}{2 + \sigma^2}, \qquad
   Z = \frac{2 c_s \delta \tau}{\Delta z}, \qquad
   Z_{crit} = \frac{2 \sqrt{1 + \sigma^2}}{\max(\sigma^2, 10^{-4}) \, (1 + b) / 2},

where :math:`c_s = \sqrt{\gamma p / \rho}` is the sound speed (evaluated with the dry
:math:`\gamma`, also with moisture) and :math:`\Delta z` the vertical grid spacing at the face,
we take

.. math::

   \beta_s = \beta_{lo} + w(s) \left( \beta_{hi} - \beta_{lo} \right), \qquad
   w(s) = s^2 (3 - 2 s), \qquad
   s = \min\left(\max\left(\frac{Z - \alpha Z_{crit}}{(1 - \alpha) Z_{crit}}, \, 0\right), \, 1\right),

with :math:`\alpha = 0.5`, where :math:`\beta_{lo}` is the smaller root of

.. math::

   \left(1 - \lambda^2\right) \beta^2 - 2 \left(1 + \lambda^2 + \sigma^2\right) \beta
   + \left(1 - \lambda^2 + 2 \sigma^2\right) = 0

(evaluated as :math:`\beta_{lo} = 2 c / (-b_q + \sqrt{b_q^2 - 4 a c})` for the quadratic
:math:`a \beta^2 + b_q \beta + c`, which does not cancel and remains finite as
:math:`1 - \lambda^2 \to 0`), and

.. math::

   \beta_{hi} = \min\left( \frac{2 \sigma^2 + 1 - \lambda}{1 + \lambda}, \, 1 \right).

The low-:math:`Z` value :math:`\beta_{lo}` follows the low-dissipation branch of the maximum
amplification factor, which controls the weak, propagating instability at small :math:`Z`, and
the high-:math:`Z` value :math:`\beta_{hi}` the high-dissipation branch, which controls the
strong, non-propagating instability at large :math:`Z`.  Each is the :math:`\beta_s` at which
the amplification factor on its branch equals :math:`\lambda`; for :math:`\lambda = 1` they
reduce to the neutral stability limits :math:`b` and :math:`\min(\sigma^2, 1)`.  Because the
target is set through :math:`\lambda` rather than through the terrain slope, no floor on
:math:`\sigma^2` is needed to obtain damping over flat terrain.  :math:`Z_{crit}` is where the
low-dissipation branch ceases to apply; it is evaluated with :math:`\beta_2` taken from the
neutral low-:math:`Z` value :math:`b`, and :math:`\sigma^2` is bounded below by
:math:`10^{-4}` there only to avoid a division by zero.  Rather than switching between the two
branches at :math:`Z_{crit}`, which would make :math:`\beta_s` jump between faces, stages or
substeps, the smoothstep weight :math:`w` blends them over
:math:`Z \in [\alpha Z_{crit}, Z_{crit}]`: :math:`\beta_s = \beta_{lo}` for
:math:`Z \le \alpha Z_{crit}` and :math:`\beta_s = \beta_{hi}` for :math:`Z \ge Z_{crit}`.

Note that the only upper cap on :math:`\beta_s` is the one in :math:`\beta_{hi}`: on faces with
:math:`\sigma^2 \ge \lambda` and :math:`Z \ge Z_{crit}` (e.g.
:math:`Z_{crit} \approx 4.2` for :math:`\sigma^2 = 1`), we get :math:`\beta_s = 1`, i.e. a
fully implicit, first-order and strongly damping, vertical acoustic update on those faces.

The vertical flux on a face is then weighted by
:math:`\beta_1` and :math:`\beta_2` of that face, and the :math:`W^{\prime \prime}` equation on a
face by :math:`\beta_2` of that face, so that the entries of the tridiagonal system for the face
:math:`k` carry :math:`\beta_2` of face :math:`k` times :math:`\beta_2` of face :math:`k-1`,
:math:`k` or :math:`k+1`.  Without terrain, :math:`\sigma^2 = 0`, so
:math:`Z_{crit} = 4 \times 10^4` and in practice :math:`\beta_s = \beta_{lo} = \beta_{hi} =
(1 - \lambda)/(1 + \lambda)`, :math:`\approx 0.0101` for the default :math:`\lambda = 0.98`.  Since the amplification factor applies each
substep, the damping of the least-damped mode over a large step is :math:`\lambda^{n_{sub}}`.
Over flat terrain, ``erf.use_variable_beta_s`` therefore gives less acoustic damping than the
default constant :math:`\beta_s = 0.1`; only the target amplification factor on each face is
met.

If ``erf.use_variable_beta_s`` is not given in the inputs, the constant :math:`\beta_s` is
raised where it would be unstable.  On a terrain-fitted mesh with implicit substepping, ERF
compares ``erf.beta_s`` with :math:`\beta_{hi}` of the largest :math:`\sigma^2 = h_\xi^2 +
h_\eta^2` over the :math:`w`-faces of each level whenever the level has a new set of grids (at
initialization, on the first step after a restart, and right after a regrid, before the new
grids take a step), and every coarse step on a moving terrain.  :math:`\beta_{hi}` is the
high-:math:`Z` limit, above which every :math:`Z` is damped to :math:`\lambda`; for
:math:`\lambda = 1` it is the neutral limit :math:`\min(\sigma^2, 1)`.  If ``erf.beta_s`` is
below it on any level, ``erf.beta_s`` is raised to it for all levels for the rest of the run
(it is never lowered again) and a message is printed.  The raised value is saved in the
checkpoint, so a restarted run with the same ``erf.beta_s`` and ``erf.beta_s_lambda`` keeps it.
Setting ``erf.use_variable_beta_s = false`` explicitly keeps the constant ``erf.beta_s`` as
given, stable or not, and ``erf.use_variable_beta_s = true`` uses the variable
:math:`\beta_s` above.

To solve the coupled system, we first evolve the equations for :math:`U^{\prime \prime, \tau + \delta \tau}`  and
:math:`V^{\prime \prime, \tau + \delta \tau}` explicitly using :math:`\Theta^{\prime \prime, \tau}` which is already known.
We then solve a tridiagonal system for :math:`W^{\prime \prime, \tau + \delta \tau}`, and once :math:`W^{\prime \prime, \tau + \delta \tau}`
is known, we update :math:`\rho^{\prime \prime, \tau + \delta \tau}` and :math:`\Theta^{\prime \prime, \tau + \delta \tau}.`

In addition to the acoustic off-centering, divergence damping is also applied
to control horizontally propagating sound waves.

.. math::

   p^{\prime\prime,\tau*} = p^{\prime\prime,\tau}
     + \beta_d \left( p^{\prime\prime,\tau} - p^{\prime\prime,\tau-\delta\tau} \right)

where :math:`\tau*` is the forward projected value used in RHS of the acoustic
substepping equations for horizontal momentum. According to Skamarock et al,
this is equivalent to including a horizontal diffusion term in the continuity
equation. A typical damping coefficient of :math:`\beta_d = 0.1` is used by default, as in
WRF; it can be set with ``erf.beta_d``, which must lie in :math:`[0, 1]`.
