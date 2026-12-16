.. _sec:SuperDroplets:

Super-Droplets Method (SDM)
===========================

The super-droplet method (SDM) is a particle-based, probabilistic approach for the simulation of cloud microphysics.
Unlike the bulk parametrization and spectral bin methods, SDM directly tracks computational particles (called "super-droplets")
that represent multiple real droplets with identical attributes. This Lagrangian approach enables accurate simulation of
detailed cloud microphysical processes with reasonable computational cost.

.. note::

   To use SDM, build ERF with particles enabled i.e., ``USE_PARTICLES=TRUE``
   with GNU Make or ``-D ERF_ENABLE_PARTICLES=TRUE`` with CMake.

The super-droplet method represents the condensed phase with Lagrangian
particles rather than with bulk mixing ratios.  Each particle carries a
multiplicity -- the number of real droplets it stands for -- together with the
mass of each condensate species and of each aerosol it contains.  The method is
selected with ``erf.moisture_model = SuperDroplets``; see
:ref:`Microphysics` for where it sits among the other moisture models, and
:ref:`sec:Plotfile3DReference` for the per-species plotfile names it provides.

Overview and Method
-------------------

The implementation in ERF is based on the method described in Shima et al., 2009 (Q. J. R. Meteorol. Soc., 135: 1307-1320)
for warm-rain processes, extended to include cold processes (ice, snow, and graupel formation) following the development
described in Shima et al., 2020 (Geosci. Model Dev., 13: 4107-4157). The key innovation is the concept of a super-droplet:
a computational particle that represents :math:`\xi_i(t)` identical physical droplets, where :math:`\xi_i(t)` is the multiplicity.
Each super-droplet has its own position :math:`\mathbf{x}_i(t)` and attributes :math:`\mathbf{a}_i(t)` that characterize
the state of the :math:`\xi_i(t)` physical droplets it represents.

For the warm-rain and mixed-phase cloud system implemented in ERF, the attributes are:

**For liquid droplets:**

- Equivalent radius of water, :math:`R_i(t)`, representing the amount of water the droplet contains
- Mass of solute contained in the droplet, :math:`M_i(t)`, for multiple aerosol species
- Freezing temperature, :math:`T^{fz}_i`, determined by ice nucleation active surface sites (INAS) on insoluble aerosol particles
- Additional species masses for multi-component systems

**For ice particles:**

- Equatorial radius :math:`a_i(t)` and polar radius :math:`c_i(t)` representing the ice particle's spatial extent (porous spheroid approximation)
- Apparent density :math:`\rho^i_i(t)` representing the particle's internal structure (accounting for porosity and branching)
- Rime mass :math:`m^{rime}_i(t)` recording mass obtained through riming
- Number of monomers :math:`n^{mono}_i(t)` representing the number of primary ice crystals in aggregates
- Freezing temperature :math:`T^{fz}_i` and aerosol masses (inherited from the droplet upon freezing)

The total number of physical droplets represented is :math:`N_r(t) = \sum_{i=1}^{N_s(t)} \xi_i(t)`, where :math:`N_s(t)`
is the number of super-droplets in the simulation domain.

Initialization of Super-Droplets
--------------------------------

The initialization process creates super-droplets in the computational domain with prescribed spatial and attribute distributions.
The implementation supports multiple initialization regions and allows flexible specification of particle properties.

Spatial Distribution
~~~~~~~~~~~~~~~~~~~~

Super-droplets can be initialized with two spatial distribution types (``initial_distribution_type``):

**Uniform Distribution**: Particles are placed uniformly within a rectangular box defined by ``particle_box_lo`` and ``particle_box_hi``.
Within each grid cell that intersects the initialization box, the specified number of super-droplets per cell (``initial_particles_per_cell``)
are created. If the initialization box is smaller than a grid cell (subgrid initialization), particles are placed only in cells
that contain the box.

**Bubble Distribution**: Particles are placed uniformly within an ellipsoidal bubble defined by ``particle_bubble_center`` (center position)
and ``particle_bubble_radius`` (radii in each direction). The bubble region is determined by:

.. math::
   \sqrt{\left(\frac{x-x_c}{r_x}\right)^2 + \left(\frac{y-y_c}{r_y}\right)^2 + \left(\frac{z-z_c}{r_z}\right)^2} \leq 1

where :math:`(x_c, y_c, z_c)` is the bubble center and :math:`(r_x, r_y, r_z)` are the radii.

Particle Position
~~~~~~~~~~~~~~~~~

Within each grid cell, super-droplet positions can be assigned in two ways controlled by ``place_randomly_in_cells``:

- **Random placement** (default): Particles are randomly distributed within the cell or initialization region using a uniform random distribution.
  For bubble distributions, random positions are generated using spherical coordinates with uniform angular distribution and radial
  position sampled to ensure uniform volume distribution.

- **Fixed placement**: Particles are placed at the cell center or initialization region center.

For terrain-following coordinates, the vertical particle position is stored as the computational coordinate, so no terrain
adjustment is applied at initialization; the mapping to physical height is performed where the particle interacts with the mesh.

Attribute Distribution
~~~~~~~~~~~~~~~~~~~~~~

Each super-droplet is assigned physical attributes including masses of water vapor/condensate species and aerosol species.
The mass distribution for each species and aerosol can be specified independently using one of four distribution types:

**mass_constant**: All super-droplets have the same mass for the species, set to ``initial_species_mean_mass_<NAME>`` or ``initial_aerosol_mean_mass_<NAME>``.

**mass_exponential**: Masses are sampled from an exponential distribution with mean ``initial_species_mean_mass_<NAME>`` or ``initial_aerosol_mean_mass_<NAME>``,
truncated between the minimum and maximum mass values.

**radius_log_normal**: Dry radii are sampled from a log-normal distribution with mean radius ``initial_species_mean_radius_<NAME>`` or
``initial_aerosol_mean_radius_<NAME>`` and geometric standard deviation ``initial_species_geomstd_radius_<NAME>`` or ``initial_aerosol_geomstd_radius_<NAME>``.
The mass is computed from the radius using the species density.

**radius_lognormal_autorange**: Similar to ``radius_log_normal``, but the minimum and maximum radii are automatically determined
from the distribution parameters to capture the specified range of the distribution.

Multiplicity Assignment
~~~~~~~~~~~~~~~~~~~~~~~

The multiplicity :math:`\xi_i` (number of physical droplets represented by each super-droplet) can be assigned using two methods
specified by ``multiplicity_type``:

**Constant multiplicity**: Each super-droplet represents the same number of physical particles. The multiplicity is computed as:

.. math::
   \xi = \left\lceil \frac{N_\text{par}}{N_\text{SD}} \right\rceil

where :math:`N_\text{par}` is the total number of physical particles per cell (from ``initial_number_density`` times cell volume)
and :math:`N_\text{SD}` is the number of super-droplets per cell (``initial_particles_per_cell``).

**Sampled multiplicity**: Multiplicities are sampled from the mass/radius distribution to better represent the underlying
size distribution. The sampled multiplicities are scaled to ensure the total number of physical particles matches the specified
number density. This approach can provide better statistical representation of the particle size distribution, especially for
broad distributions. Each varying component (species or aerosol) of a super-droplet is sampled uniformly in the logarithm of its
mass or radius, independently of the others, so the weight of the super-droplet is the product of the probability densities, in
the logarithm, of its varying components at their sampled values; constant components weight it only when none varies. The weights are rescaled
cell by cell, which widens the sampled distributions when a few super-droplets carry most of a cell's weight. With several
varying components this happens sooner, more so for wide sampling ranges around narrow distributions: for a core radius sampled
over :math:`0.5-15\,\mu\mathrm{m}` with geometric standard deviation 1.7 and a coating radius over
:math:`1\,\mathrm{nm}-1\,\mu\mathrm{m}` with 1.5, the standard deviation of the logarithm of each radius is about 22% too large at
16 super-droplets per cell, 4% at 64, and 2% at 128.

Effective Radius and Total Mass
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

After assigning species and aerosol masses, each super-droplet's effective radius and total mass are computed. The effective
radius accounts for the water content, soluble species (which affect the droplet solution properties), and insoluble species
(which form cores within the droplet):

.. math::
   r_\text{eff} = \left(\frac{m_w + m_s + \frac{\rho_w}{\rho_{ins}}m_{ins}}{\frac{4}{3}\pi\rho_w}\right)^{1/3}

where:
- :math:`r_\text{eff}` is the effective radius of the droplet
- :math:`m_w` is the water mass
- :math:`m_s` is the total mass of soluble species and aerosols
- :math:`m_{ins}` is the total mass of insoluble species and aerosols
- :math:`\rho_w` is the water density
- :math:`\rho_{ins}` is the weighted average density of insoluble components

The total mass stored in the super-droplet includes all species and aerosol masses:

.. math::
   m_\text{total} = m_w + \sum_{j=1}^{N_\text{sp}} m_{\text{sp},j} + \sum_{j=1}^{N_\text{ae}} m_{\text{ae},j}

where:
- :math:`m_\text{total}` is the total mass of the droplet
- :math:`N_\text{sp}` is the number of species
- :math:`m_{\text{sp},j}` is the mass of species j
- :math:`N_\text{ae}` is the number of aerosol types
- :math:`m_{\text{ae},j}` is the mass of aerosol type j

Density Scaling
~~~~~~~~~~~~~~~

If ``density_scaling`` is enabled, super-droplet multiplicities are scaled by the local air density after initialization. This
allows the number of physical droplets to vary with altitude, reflecting realistic atmospheric conditions where particle
concentrations typically decrease with height.

Multiple Initializations
~~~~~~~~~~~~~~~~~~~~~~~~

The implementation supports multiple initialization regions (``num_initializations``), each with its own spatial distribution,
particle count, and attribute distributions. Parameters for each region are specified with the prefix ``super_droplets_moisture.N``
where ``N`` is the initialization index (0, 1, 2, ...). This allows complex initial conditions with multiple cloud regions or
layers with different properties.

Microphysical Processes
-----------------------

Motion and Sedimentation
~~~~~~~~~~~~~~~~~~~~~~~~

Droplets are assumed to immediately reach their terminal velocity. The motion of each super-droplet is governed by:

.. math::
   \mathbf{v}_i(t) &= \mathbf{U}(\mathbf{x}_i) - \hat{\mathbf{z}}v_\infty(R_i), \\
   \frac{d\mathbf{x}_i}{dt} &= \mathbf{v}_i,

where:

- :math:`\mathbf{v}_i(t)` is the velocity vector of the super-droplet
- :math:`\mathbf{U}(\mathbf{x}_i)` is the wind velocity at the droplet position
- :math:`\hat{\mathbf{z}}` is the unit vector in the vertical direction
- :math:`v_\infty(R_i)` is the terminal velocity of the droplet
- :math:`R_i` is the radius of the droplet
- :math:`\mathbf{x}_i` is the position of the super-droplet

The terminal velocity :math:`v_\infty` depends on the particle phase. Liquid drops follow the three-regime
cloud-and-rain parameterization of Beard (1976) (as implemented in SCALE-SDM), in which the velocity is recovered
from the Reynolds number :math:`N_{Re}` of the falling drop:

.. math::
   v_\infty = \frac{\mu\, N_{Re}}{\rho\, d}, \qquad d = 2R,

where :math:`\mu` is the dynamic viscosity of air, :math:`\rho` is the air density, and :math:`d` is the drop
diameter. Small cloud droplets (:math:`d \lesssim 19\,\mu\mathrm{m}`) follow Stokes' law with a Cunningham slip
correction:

.. math::
   v_\infty = \frac{(\rho_w - \rho)\, g\, d^2}{18\,\mu}\left(1 + 2.51\,\frac{\lambda}{d}\right),

with :math:`\lambda` the mean free path of air. For larger drops the Reynolds number is recovered from the Davies
(Best) number :math:`N_{Da} = 4\rho(\rho_w-\rho)g\,d^3/(3\mu^2)`, for cloud droplets and small raindrops, or from
the Bond number :math:`N_{Bo} = 4(\rho_w-\rho)g\,d^2/(3\sigma)` together with a physical-property group, for large
raindrops, through the empirical fits of Beard (1976); here :math:`\sigma` is the surface tension of water.

The measured fall speed of raindrops levels off toward a plateau rather than increasing without bound (Gunn and
Kinzer, 1949). The drop radius is therefore capped at :math:`R \le 4\,\mathrm{mm}` when evaluating the liquid-drop
fall speed, holding the speed at this plateau and avoiding the unphysical divergence of the large-drop fit at very
large radii. The simpler Rogers-Yau and Atlas-Ulbrich formulae are also available. Frozen and mixed-phase particles
fall at the Böhm ice speed and a meltwater-weighted blend, described among the cold microphysical processes below.

**MAC velocity interpolation and trajectory time integration**

On ERF's staggered MAC grid, standard trilinear interpolation (``wall_normal_interp = linear`` with
``wall_tangential_interp = ext_dir``) linearly interpolates the wall-normal velocity between the wall face
(:math:`u_n = 0`) and the first interior face (:math:`\eta \in [0, 1]`), even adjacent to a ``NoSlipWall`` or
``surface_layer`` boundary where continuity and no-slip enforce :math:`\partial u_n / \partial n = 0` at the wall
so that :math:`u_n(\eta) = \mathcal{O}(\eta^2)`. Meanwhile, in the wall half-cell :math:`\eta \in [0, 1/2]`,
2-point linear tangential interpolation against the MAC ghost cell produces a nonzero slip velocity
:math:`\frac{1}{2}(u_0 + u_\text{wall})` at :math:`\eta = 0` on a ``NoSlipWall`` (where the ghost cell holds
:math:`u_\text{wall}`) and linearly extrapolates ``hoextrap`` (:math:`u_{-1} = 2 u_0 - u_1`, giving
:math:`\frac{3}{2} u_0 - \frac{1}{2} u_1` at :math:`\eta = 0`, which can reverse sign when :math:`u_1 > 3 u_0`)
on a ``surface_layer`` boundary. In wall-bounded simulations (such as the Cloud Chamber), these near-wall profiles
break discrete solenoidal consistency in the wall-adjacent cell and produce artificial particle clustering near solid
walls and elevated boundary crossings under explicit Euler stepping.

To support wall-bounded super-droplet transport, three container-level options (under ``super_droplets_moisture.*``)
control velocity reconstruction and trajectory integration:

- ``wall_normal_interp``:
  - ``linear`` *(default)*: standard 2-node linear MAC interpolation along the velocity axis.
  - ``lagrange_3node_noslip``: centered 3-node Lagrange quadratic across a ``NoSlipWall`` or ``surface_layer`` boundary
    enforcing :math:`\partial u_n / \partial n = 0` at the wall, giving :math:`V(\eta) = (1 - \eta^2) u_0 + \eta^2 u_1`
    in the wall-adjacent cell (:math:`\eta \in [0, 1]`, :math:`C^0`-continuous with interior linear MAC at :math:`\eta = 1`).
  - ``lagrange_3node_onesided``: one-sided 3-node Lagrange quadratic using the wall face and first two interior faces
    :math:`\{0, \Delta n, 2\Delta n\}` in the wall-adjacent cell next to an impermeable wall.
  - ``divfree_consistent``: **global** 3D divergence-consistent MAC velocity reconstruction following Meyer & Jenny (2004).
    Unlike ``lagrange_3node_noslip`` and ``lagrange_3node_onesided`` (which modify only the wall-adjacent cell),
    ``divfree_consistent`` switches velocity interpolation **across the entire domain** to :math:`C^1` quadratic cardinal
    B-splines along each component's normal direction paired with linear (hat) weights in the two transverse directions in
    the interior, and matched wall half-cell polynomials on :math:`\eta \in [0, 1/2]`, so that :math:`\nabla \cdot \mathbf{U}_{\text{interp}}`
    equals the trilinear interpolation of the discrete cell-centered MAC divergence. Because this reconstruction is formulated
    in index space, exact pointwise :math:`\nabla \cdot \mathbf{U}_{\text{interp}} = 0` holds **only on uniform Cartesian grids**
    (not with stretched vertical spacing or terrain-fitted coordinates; on moving ``NoSlipWall`` boundaries it also assumes a
    spatially uniform tangential wall velocity).
- ``wall_tangential_interp`` (applied in the wall half-cell :math:`\eta \in [0, 1/2]` adjacent to ``NoSlipWall`` and
  ``surface_layer`` boundaries):
  - ``ext_dir`` *(default unless ``wall_normal_interp = divfree_consistent``)*: uses the MAC ghost cell directly with linear
    weights.
  - ``foextrap``: zero-gradient reconstruction (:math:`v_t(\eta) = u_0`), preserving the cell-averaged tangential velocity.
    Because ``foextrap`` ignores the wall velocity, ERF aborts at startup if ``foextrap`` is selected together with a moving
    ``NoSlipWall`` (nonzero tangential ``<face>.velocity``).
  - ``reflect_odd``: linear profile reaching the wall velocity at :math:`\eta = 0`:
    :math:`v_t(\eta) = (1 - 2\eta) u_\text{wall} + 2\eta u_0` on ``NoSlipWall`` (using :math:`u_\text{wall}` from the MAC
    ghost cell, so moving walls via ``<face>.velocity`` are respected) and :math:`2\eta u_0` on stationary ``surface_layer``
    boundaries.
  - ``divfree_noslip`` *(automatic default when ``wall_normal_interp = divfree_consistent``)*: cell-average-preserving
    quadratic profile :math:`v_t(\eta) = [1 - \phi_0(\eta)] u_\text{wall} + \phi_0(\eta) u_0` with
    :math:`\phi_0(\eta) = 8\eta - 12\eta^2` on ``NoSlipWall`` (and :math:`\phi_0(\eta) u_0` on stationary ``surface_layer``
    boundaries), paired with the cubic wall-normal profile :math:`u_0 + (4\eta^2 - 4\eta^3)(u_1 - u_0)` on
    :math:`\eta \in [0, 1/2]`. Combining ``divfree_consistent`` with an explicit ``ext_dir`` or ``reflect_odd`` is rejected at
    startup because it breaks solenoidal consistency in the wall half-cell.
- ``advection_integrator``:
  - ``forward_euler`` *(default; alias ``euler``)*: 1-stage explicit Euler update.
  - ``rk2`` *(alias ``midpoint``)*: 2-stage explicit midpoint update evaluated on the **frozen** flow velocity field at
    :math:`t^n` (not at :math:`t^n + \Delta t / 2`). This is second-order accurate for steady/frozen velocity fields—eliminating
    first-order centrifugal streamline drift in steady cellular or vortical flows—and first-order in time for unsteady flows.
    After the position update, the particle's stored local flow velocity is refreshed at the updated particle position (for
    particles remaining inside the domain) rather than retaining the midpoint velocity.

Condensation and Evaporation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The growth/shrinkage of droplets through condensation/evaporation is described by Köhler theory, which accounts for both
curvature and solution effects:

.. math::
   R_i \frac{dR_i}{dt} = \frac{(S_v-1) - \frac{a_K}{R_i} + \frac{b_K}{R_i^3}}{F_k + F_d},

where:

- :math:`R_i` is the radius of the droplet
- :math:`S_v` is the ambient saturation ratio (ratio of vapor pressure to saturation vapor pressure)
- :math:`a_K` is the curvature coefficient, given by :math:`a_K = \frac{2\sigma}{R_v \rho_w T}`, where:
  - :math:`\sigma` is the surface tension of water
  - :math:`R_v` is the specific gas constant for water vapor
  - :math:`\rho_w` is the density of liquid water
  - :math:`T` is the temperature
- :math:`b_K` is the solution coefficient, given by :math:`b_K = \frac{3 i M_i M_w}{4\pi \rho_w M_s}`, where:
  - :math:`i` is the van't Hoff factor (degree of ionic dissociation)
  - :math:`M_i` is the mass of solute in the droplet
  - :math:`M_w` is the molecular weight of water
  - :math:`M_s` is the molecular weight of the solute
- :math:`F_k` and :math:`F_d` are thermodynamic and diffusion terms:

.. math::
   F_k &= \left(\frac{L_v}{R_v T} - 1\right) \frac{L_v\rho_{w}}{K_T T}, \\
   F_d &= \frac{\rho_{w} R_v T}{D_v e_s(T)},

where:
- :math:`L_v` is the latent heat of vaporization for water
- :math:`K_T` is the thermal conductivity of air
- :math:`D_v` is the molecular diffusion coefficient of water vapor in air
- :math:`e_s(T)` is the saturation vapor pressure at temperature :math:`T`

The implementation uses an implicit time integration scheme (backward Euler or higher-order methods like Runge-Kutta)
with a Newton-Raphson solver to solve this nonlinear ordinary differential equation.

Stochastic Coalescence
~~~~~~~~~~~~~~~~~~~~~~

Coalescence (collision and merging) of droplets is treated probabilistically. For two super-droplets :math:`j` and :math:`k`
in a well-mixed volume :math:`\Delta V`, the coalescence probability during time interval :math:`\Delta t_c` is:

.. math::
   P_{jk}^{(s)} = \max(\xi_j, \xi_k) \frac{K_{coal}(R_j, R_k) \Delta t_c}{\Delta V},

where:
- :math:`P_{jk}^{(s)}` is the probability of collision between super-droplets j and k
- :math:`\xi_j` and :math:`\xi_k` are the multiplicities of the super-droplets
- :math:`K_{coal}(R_j, R_k)` is the coalescence kernel
- :math:`\Delta t_c` is the coalescence time step
- :math:`\Delta V` is the volume in which coalescence is considered

The coalescence kernel is given by:

.. math::
   K_{coal}(R_j, R_k) = E_{coll}(R_j, R_k) \pi(R_j + R_k)^2 |\mathbf{v}_j - \mathbf{v}_k|

where:
- :math:`E_{coll}(R_j, R_k)` is the collection efficiency accounting for flow deflection and droplet bounce effects
- :math:`R_j` and :math:`R_k` are the radii of the two droplets
- :math:`\mathbf{v}_j` and :math:`\mathbf{v}_k` are the velocities of the two droplets

When super-droplets :math:`j` and :math:`k` coalesce (assuming :math:`\xi_j > \xi_k` without loss of generality),
:math:`\min(\xi_j, \xi_k)` pairs of physical droplets merge:

.. math::
   \xi'_j &= \xi_j - \xi_k, \quad \xi'_k = \xi_k, \\
   R'_j &= R_j, \quad R'_k = (R_j^3 + R_k^3)^{1/3}, \\
   M'_j &= M_j, \quad M'_k = M_j + M_k.

This formulation preserves the number of super-droplets in most cases, maintaining accuracy even as the number of physical
droplets changes dramatically.

The Monte Carlo scheme for coalescence achieves :math:`O(n_s)` computational cost (where :math:`n_s` is the number of
super-droplets in a grid cell) by examining only :math:`[n_s/2]` randomly generated, non-overlapping pairs rather than
all possible :math:`n_s(n_s-1)/2` pairs. The coalescence probability is scaled accordingly.

Several collision kernels are implemented:

- **Golovin kernel**: :math:`K = b(X_j + X_k)` where :math:`X = \frac{4\pi}{3}R^3` (primarily for testing)
- **Sedimentation kernel**: Based on geometric collision cross-section
- **Long's kernel**: Empirical formula for gravitational collision
- **Hall's kernel**: Table-based collection efficiency for realistic cloud conditions

Cold Microphysical Processes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The SDM implementation includes cold processes that lead to ice, snow, and graupel formation, following the porous spheroid
approximation approach described in Shima et al., 2020.

**Ice Particle Representation**

Ice particles are approximated as porous spheroids characterized by:

- Equatorial radius :math:`a` and polar radius :math:`c` defining the spatial extent
- Aspect ratio :math:`\phi = c/a` (prolate spheroids for columns with :math:`\phi > 1`, oblate spheroids for plates/dendrites with :math:`\phi < 1`)
- Apparent density :math:`\rho^i` representing internal structure (hollowing, branching, riming)
- Volume :math:`V = \frac{4\pi}{3}a^2c` and mass :math:`m = \rho^i V`

**Immersion/Condensation and Homogeneous Freezing**

Supercooled droplets freeze when the ambient temperature falls below their freezing temperature :math:`T^{fz}`. The freezing
temperature is determined by the ice nucleation active surface site (INAS) density on insoluble aerosol particles using
the singular hypothesis framework. Upon freezing, the resulting ice crystal is initially spherical with true ice density
:math:`\rho^i_{true} \approx 916.8` kg m\ :sup:`-3`.

**INAS-Based Freezing Temperature Initialization**

The freezing temperature (:math:`T^{fz}`) of each droplet is initialized using the ice nucleation active site (INAS) density
parameterization from Niemand et al. (2012). This approach assigns a freezing temperature based on the total surface area of
ice-nucleating particles (INPs) contained within the droplet:

1. The total surface area of INPs is computed for each superdroplet:

.. math::
   A_\text{INP} = \sum_{i=1}^{N_\text{sp}} \frac{m_{i}}{\rho_{i}} \cdot \frac{3}{r_{i}} \cdot \mathcal{I}_\text{INP,i} + \sum_{j=1}^{N_\text{ae}} \frac{m_{j}}{\rho_{j}} \cdot \frac{3}{r_{j}} \cdot \mathcal{I}_\text{INP,j}

where :math:`m_i` is the mass of species :math:`i`, :math:`\rho_i` is its density, :math:`r_i` is the characteristic radius of the
particle, and :math:`\mathcal{I}_\text{INP,i}` is an indicator function that is 1 if the species is an INP and 0 otherwise.

2. The INAS density parameterization from Niemand et al. (2012) is used to calculate the freezing temperature. The INAS density
:math:`n_s(T)` (m\ :sup:`-2`) is given by:

.. math::
   \log_{10} n_s(T) = a \cdot (T - 273.15) + b

where :math:`a = -0.517` and :math:`b = 8.934` are fitted parameters for mineral dust.

3. The probability of freezing is:

.. math::
   P_\text{freeze}(T) = 1 - \exp(-A_\text{INP} \cdot n_s(T))

4. Using inverse transform sampling with a uniform random number :math:`u \in [0,1]`, the freezing temperature is calculated as:

.. math::
   T^{fz} = 273.15 + \frac{1}{a} \left[ \log_{10}\left(\frac{-\log(1-u)}{A_\text{INP}}\right) - b \right]

During water-water coalescence events, the freezing temperature of the resulting droplet is set to:

.. math::
   T^{fz}_\text{new} = \max(T^{fz}_1, T^{fz}_2)

This preserves the highest freezing temperature (most ice-active) property during droplet collisions.

**Deposition and Sublimation**

Ice particle growth and sublimation through vapor diffusion follows:

.. math::
   \frac{dm_i}{dt} = 4\pi C D_v(\rho_{vi} - \rho^{sfc}_{vi})f_{vnt} = 4\pi C\frac{S^i_i - 1}{F^i_k + F^i_d}f_{vnt}

where :math:`C(a,c)` is the electric capacitance of the spheroid, :math:`S^i_i` is the saturation ratio over ice,
:math:`f_{vnt}` is the ventilation coefficient, and :math:`F^i_k` and :math:`F^i_d` are thermodynamic and diffusion terms.

The **primary growth habit** (columnar vs planar preference) is controlled by the inherent growth ratio :math:`\Gamma(T)`:

.. math::
   \frac{dc_i}{da_i} = \Gamma(T_i)f_{vnt}\frac{c_i}{a_i} =: \Gamma^*\frac{c_i}{a_i}

The **secondary growth habit** (solid vs hollow, plate vs dendritic) is expressed through the deposition density :math:`\rho_{dep}`,
which represents the apparent density of newly deposited ice. For deposition:

.. math::
   dV_i = \frac{dm_i}{\rho_{dep}}, \quad \text{for } dm_i \geq 0

For sublimation, the particle density is preserved: :math:`\rho_{sbl} = \rho^i_i`.

**Melting**

When the ambient temperature rises above :math:`0^\circ\mathrm{C}`, the ice core melts gradually, following the
time-dependent heat balance of Seifert and Beheng (2006). The melt rate of the ice core is:

.. math::
   \frac{dm_i}{dt} = -\frac{4\pi C}{L_f}\left[ K\, f_{vnt}\, (T - T_0)
       + \frac{L_v D_v}{R_v}\, f_{vnt} \left(\frac{e_\infty}{T} - \frac{e_{s,w}(T_0)}{T_0}\right) \right],

where :math:`C(a,c)` is the capacitance of the spheroid, :math:`L_f` and :math:`L_v` are the latent heats of fusion
and vaporization, :math:`K` is the thermal conductivity of air, :math:`D_v` is the vapor diffusivity, :math:`R_v` is
the vapor gas constant, :math:`T_0 = 273.15` K is the melting point, :math:`e_\infty` is the ambient vapor pressure,
and :math:`e_{s,w}(T_0)` is the saturation pressure over water at :math:`T_0`. The two bracketed terms are the
sensible heat conducted from the warm air and the latent heat carried by the vapor flux to the wet surface.

The meltwater accumulates on the ice rather than being shed immediately, so the super-droplet becomes a mixed
(wet) ice-water particle. The ice core shrinks while its aspect ratio and apparent density are preserved, and the
accumulated water is released as a pure raindrop only once the ice core has melted completely. A mixed particle
that re-enters subfreezing air refreezes its liquid film back onto the core. This gradual treatment retains, for
each particle, the mixed-phase state through which it falls, and differs from the instantaneous melting of earlier
super-droplet ice schemes (Shima et al., 2020).

**Riming**

Riming occurs when supercooled droplets are collected by ice particles and freeze on contact. The collision-riming kernel is:

.. math::
   K_{rime} = E_{rime} A_g |v^\infty_j - v^\infty_k|

where :math:`E_{rime}` is the collection efficiency and :math:`A_g` is the geometric cross-sectional area.

The frozen droplet is characterized by a rime density :math:`\rho_{rime}` that depends on impact velocity and surface temperature.
The filling-in approximation is used: the maximum dimension is preserved as unrimed crystals gradually grow into quasi-spherical
graupel particles. For graupels (aspect ratio :math:`0.8 < \phi \leq 1.25`), the model accounts for tumbling by preserving
the minor dimension during riming.

**Aggregation**

Ice particle aggregation is treated with a collision-aggregation kernel:

.. math::
   K_{agg} = E_{agg}\left(A^{1/2}_j + A^{1/2}_k\right)^2 |v^\infty_j - v^\infty_k|

where :math:`E_{agg} = 0.1` is the aggregation efficiency and :math:`A` is the projected area.

When two ice particles aggregate, the model accounts for compaction of fluffy snowflakes. The resultant aggregate's
apparent density is interpolated between a minimum density (assuming no shape change and more empty space) and the
volume-weighted average density (assuming complete compaction), based on how close the initial density is to a critical
compaction density :math:`\rho^i_{crt} = 10` kg m\ :sup:`-3`.

**Terminal Velocity of Ice and Mixed Particles**

The fall speed of a frozen particle uses the Böhm (1989, 1992, 1999) drag relation in the porous-spheroid form of
Shima et al. (2020). As for liquid drops, the velocity follows from the Reynolds number,

.. math::
   v_\infty = \frac{\mu\, N_{Re}}{\rho\, d}, \qquad d = 2 a_i,

where the characteristic diameter :math:`d = 2 a_i` is the equatorial extent of the spheroid (Böhm's definition).
The Reynolds number is recovered from the Best (Davies) number

.. math::
   X = \frac{8\, m\, g\, \rho}{\pi\, \mu^2\, \max(\phi_i, 1)\, \max(q_i^{1/4}, q_i)},

where :math:`m` is the particle mass, :math:`g` is gravity, :math:`\phi_i = c_i/a_i` is the aspect ratio, and
:math:`q_i = A_i/A^{ce}_i` is the area ratio. The projected area :math:`A_i` accounts for porosity,

.. math::
   A_i = A^{ce}_i \left(\frac{\rho^i_i}{\rho^i_{true}}\right)^{\kappa(\phi_i)}, \qquad \kappa(\phi_i) = \exp(-\phi_i),

with :math:`A^{ce}_i = \pi a_i \max(a_i, c_i)` the circumscribed ellipse area, so that
:math:`q_i = (\rho^i_i/\rho^i_{true})^{\exp(-\phi_i)}`. At large values the Best number is corrected as

.. math::
   X' = X\,\frac{1 + (X/X_0)^2}{1 + 1.6\,(X/X_0)^2}, \qquad X_0 = 2.8\times 10^6,

and :math:`N_{Re}(X')` then follows from the Böhm drag law, whose coefficients depend on :math:`\phi_i` and
:math:`q_i`. The dependence on mass, aspect ratio, and porosity captures the slower fall of non-spherical,
low-density ice.

A mixed (partially melted) particle carries both an ice core and a liquid film, and falls faster than its dry ice
frame but slower than the equivalent raindrop. Following Frick et al. (2013, Geosci. Model Dev., 6: 1925-1939), its
terminal velocity is interpolated between these two limits by the liquid mass fraction :math:`\ell = m_w/(m_w + m_i)`:

.. math::
   v_\infty = v^{ice}_\infty + \left(v^{rain}_\infty - v^{ice}_\infty\right)\Psi(\ell), \qquad
   \Psi(\ell) = 0.246\,\ell + 0.754\,\ell^7,

where :math:`m_w` and :math:`m_i` are the meltwater and ice masses, :math:`v^{ice}_\infty` is the Böhm fall speed
evaluated for the ice core alone (mass :math:`m_i`), :math:`v^{rain}_\infty` is the Beard (1976) fall speed of a
raindrop of the combined mass :math:`m_w + m_i`, and the weight :math:`\Psi(\ell)` is an empirical fit to the
wind-tunnel data of Mitra et al. (1990). The weight rises from zero for dry ice to unity once the core has melted.
Evaluating the ice fall speed from the ice-core mass alone keeps the mass consistent with the drag area of the
spheroid as the core melts, so the fall speed stays bounded.

Coupling with Eulerian Dynamics
-------------------------------

The super-droplets are coupled to the non-hydrostatic Eulerian dynamics through three source terms:

**Momentum coupling** through the liquid water density:

.. math::
   \rho_{lw}(\mathbf{x}, t) = \sum_{i=1}^{N_s} \xi_i m_i(t) \delta^3[\mathbf{x} - \mathbf{x}_i(t)],

where:
- :math:`\rho_{lw}(\mathbf{x}, t)` is the liquid water density at position :math:`\mathbf{x}` and time :math:`t`
- :math:`N_s` is the total number of super-droplets
- :math:`\xi_i` is the multiplicity of the super-droplet (number of physical droplets it represents)
- :math:`m_i(t) = \frac{4\pi}{3} R_i^3 \rho_{w}` is the mass of a physical droplet
- :math:`\rho_{w}` is the density of liquid water
- :math:`\delta^3` is the three-dimensional delta function

**Vapor source** from condensation/evaporation:

.. math::
   S_{vap}(\mathbf{x}, t) = -\frac{1}{\rho_{air}(\mathbf{x}, t)} \sum_{i=1}^{N_s} \xi_i \frac{dm_i(t)}{dt} \delta^3[\mathbf{x} - \mathbf{x}_i(t)].

where:
- :math:`S_{vap}(\mathbf{x}, t)` is the vapor source/sink term
- :math:`\rho_{air}(\mathbf{x}, t)` is the air density
- :math:`\frac{dm_i(t)}{dt}` is the rate of mass change of a physical droplet

**Latent heat release**:

.. math::
   \frac{L_v}{c_p} S_{vap}

where:
- :math:`L_v` is the latent heat of vaporization
- :math:`c_p` is the specific heat capacity at constant pressure

In the numerical implementation, these delta functions are smoothed onto the Eulerian grid using appropriate
interpolation functions to ensure conservation and numerical stability.

.. _superdroplets-anelastic-compatibility:

Anelastic and pseudo-incompressible compatibility
-------------------------------------------------

``SuperDroplets`` uses a thermodynamic pressure source selected independently
on each AMR level. On a level with ``erf.compressibility_type`` not ``FullyCompressible`` (Anelastic or PseudoIncompressible), the pressure supplied
to the super-droplet microphysics is the hydrostatic base-state pressure at
each cell, rather than a pressure diagnosed from the compressible equation of
state. ERF diagnoses the temperature from dry potential temperature using

.. math::

   \theta = \frac{\rho_d\theta}{\rho_d}, \qquad
   p_{\mathrm{SDM}} = p_{\mathrm{base}}, \qquad
   T = \theta\left(\frac{p_{\mathrm{base}}}{p_{\mathrm{ref}}}\right)^{R_d/c_p}.

Here :math:`\rho_d` is dry-air density, :math:`p_{\mathrm{base}}` is the
cellwise hydrostatic base-state pressure, :math:`p_{\mathrm{ref}}=10^5` Pa is
the fixed reference pressure used to define potential temperature, and
:math:`c_p` is the configured ``erf.c_p``. These pressures are in pascals.
No additional pressure or Exner-function input is required.

During an SDM microphysics source step on such a level, the pressure remains the
base-state pressure while the temperature is refreshed from the updated
potential temperature after each phase-change substep. Latent heating uses
the fixed inverse Exner factor for every process, including sequential
processes within a substep:

.. math::

   \Delta\theta =
   \left(\frac{p_{\mathrm{ref}}}{p_{\mathrm{base}}}\right)^{R_d/c_p}
   \frac{L}{c_p}\,\Delta q.

Here :math:`\Delta q` is the signed, dry-air-referenced mass transfer
and :math:`L` is the corresponding latent heat. This pressure and temperature
are supplied consistently to the scheme's saturation, phase-change,
terminal-velocity, and collision calculations. On compressible levels, SDM
diagnoses pressure and temperature from the local equation of state and uses
the local potential-temperature-to-temperature ratio for latent heating.

For example, with a particles-enabled build:

.. code-block:: text

   erf.compressibility_type = Anelastic
   erf.moisture_model = SuperDroplets

Choose compatible mesh, solver, particle, and AMR options, and validate the
selected configuration before using results for quantitative cloud-microphysics
analysis.

.. warning::

   Anelastic and pseudo-incompressible ``SuperDroplets`` execution has not been validated on CUDA or HIP
   GPUs. Check the selected particle processes, restart behavior, and AMR
   configuration before using GPU results for scientific analysis; do not
   assume reproducibility between CPU and GPU runs.

Species transport and diffusion
-------------------------------

In coupled atmospheric simulations, each additional species specified by
``super_droplets_moisture.species`` has an Eulerian vapor mixing ratio and a
condensate mixing ratio diagnosed from the super-droplets.
ERF advects the vapor with the resolved flow and applies the
configured turbulent diffusivity. Vertical turbulent diffusion includes an
implicit contribution when ``erf.implicit_moisture_diffusion`` is enabled and
the stage factor in ``erf.vert_implicit_fac`` is nonzero. These additional
species have no molecular scalar diffusion, even when molecular diffusion is
enabled for water or passive scalars.

The condensate field is a diagnostic of particle-carried mass, not a second
mass reservoir. It is not independently advected, diffused, or positivity-clipped
by the atmospheric solver. Particle motion and microphysical processes determine
its evolution. In particular, vapor diffusion alone does not represent turbulent
dispersion of condensed particles. These rules apply to the additional species;
the existing water microphysics coupling is unchanged.

For vertical implicit diffusion, the supported species boundary conditions are
zero-gradient extrapolation and prescribed Neumann gradients. If a transported
species has an unsupported vertical boundary condition, ERF issues a warning
and disables the shared moisture implicit-diffusion option. Horizontal diffusion,
explicitly treated stages, and terrain mixed terms can still constrain the
timestep. An implicit vertical solve is not an unconditional positivity or
stability guarantee for the full time integration.

AMR and particle sampling
~~~~~~~~~~~~~~~~~~~~~~~~~

Particles are assigned to the finest available AMR level containing their
positions. Newly injected particles are assigned before phase change or
condensate projection, including when ``include_advection = false``.
This assignment does not require ``split_merge_amr = true``.

Initial populations are seeded only in cells not covered by finer grids, so
refining a region does not add another copy of its prescribed particle mass.
Density scaling and condensate-based attribute initialization are completed
on each level before redistribution. If initial phase-change relaxation is
enabled, it then runs on each particle's owning level and retains the associated
vapor and latent-heat changes in the initial atmospheric state. These
initialization operations are not repeated when restarting from a checkpoint.

A restart restores the condensate fields from the checkpoint, including
fine-level averages in covered coarse cells. The ground accumulations
``rain_accum``, ``snow_accum`` and ``precip_accum`` are checkpointed on every
level. They and the per-species and per-aerosol ground accumulations
(``accum_<species>``, ``accum_<aerosol>``) are kept when the grids of a level
change, a new fine cell taking the depth, or an equal share of the amount, of
the coarse cell under it. With one-way coupling (``erf.coupling_type = OneWay``)
the coarse level does not receive what reached the ground on a fine level, so
that amount is lost where the fine level moves away or is removed. The
per-species and per-aerosol accumulations are not checkpointed: they start again
from zero after a restart. Turbulent diffusivities, including ``Kmv``, are not
checkpointed. They can be zero in the initial restart plotfile until the next
turbulence update, even when the conserved state has been restored correctly.

For additional species, cloud-in-cell projection uses only cells on the
particle's level that are not covered by finer grids. The retained weights are
renormalized, so projection at a physical wall or coarse/fine boundary preserves
the particle's represented mass. Near these boundaries the stencil is one-sided;
it does not transfer condensate mass between levels independently of particle
motion. Diagnostic condensate is refreshed after initialization, time-step
redistribution, and regridding without advancing phase change or vapor transport.
For water, ice and the other projected quantities, the share of the stencil
outside a non-periodic domain boundary is added to the adjacent boundary cell.

With ``split_merge_amr = true``, ERF also adjusts the super-droplet sampling as
particles change levels. When empty fine cells are populated from a neighboring
donor, the donor and its daughters share the original multiplicity. Each retained
daughter represents at least one real droplet; insufficient multiplicity leaves
some cells empty rather than creating physical mass. The allocation uses a fixed
cell ordering for a fixed particle population and grid decomposition. This is
not a guarantee of identical particle distributions across decompositions.

Condensate output and mass budgets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The output fields ``qv_<species>`` and ``qc_<species>`` are mixing ratios per unit
dry-air mass (:math:`\mathrm{kg\,kg^{-1}}`), whereas
``super_droplets_moisture_species_mass_density_<species>`` is particle-derived
condensate mass per physical volume (:math:`\mathrm{kg\,m^{-3}}`). Thus the
condensate density corresponding to ``qc_<species>`` is
:math:`\rho q_{c,s}`, not :math:`q_{c,s}` alone; :math:`\rho` is ERF's dry-air
density (the ``density`` output field).

For a three-dimensional mass budget, sum only uncovered cells of the AMR
hierarchy, using their physical volumes :math:`V_c`:

.. math::

   M_s = \sum_{\mathrm{composite\ cells}} V_c
         \left(\rho q_{v,s} + \rho q_{c,s}\right),
   \qquad
   M_{c,s} = \sum_{\mathrm{active\ particles}} \xi_p m_{p,s}.

Here :math:`\xi_p` is the number of real droplets represented by super-droplet
:math:`p`, and :math:`m_{p,s}` is the mass of species :math:`s` in one real
droplet. The particle sum is an independent measure of condensate mass:
do not add it to the mesh condensate term, which represents the same mass.
Phase change exchanges vapor and condensate. Account separately for injection,
precipitation, and other physical sources, sinks, or boundary fluxes when
assessing conservation; an injection run is not a closed system.

With ``dimensionality = one_d_z``, species condensate density from the reference
column (the lowest horizontal indices in each grid box) is replicated
horizontally before conversion to mixing ratio. Both normal microphysics
updates and diagnostic refreshes use this convention. It is not a horizontal
average: a volume integral over the replicated field must be interpreted using
the represented column area, rather than compared directly with an unreplicated
particle-column sum. The ``three_d``, ``two_d_xz``, and ``two_d_yz`` species
projections do not apply this extra horizontal replication.

Inflow limitations
~~~~~~~~~~~~~~~~~~

There is no per-additional-species prescribed inflow interface. Ordinary inflow
with a specified density uses a zero external value for these species;
``qv`` and ``qc`` inflow settings prescribe water only.
When inflow density is not prescribed, the existing fallback extrapolates
non-ingested conserved fields from the interior. Boundary-plane ingestion
does not supply additional species. Do not interpret water-vapor boundary
settings as non-water inflow concentrations.

Material Properties and Aerosol Species
---------------------------------------

The SDM implementation supports multiple aerosol and condensate species with different physical and chemical properties.
Each species is characterized by its material properties including density, molecular weight, ionization state (for soluble
species), and thermodynamic properties for phase change calculations.

Available Species
~~~~~~~~~~~~~~~~~

The following species are currently implemented in ERF:

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 20 20

   * - Species Name
     - Density (kg/m\ :sup:`3`)
     - Molecular Weight (kg/mol)
     - Ionization
     - Type
   * - ``H2O``
     - 1000.0
     - 0.01802
     - 0
     - Condensate (water)
   * - ``NaCl``
     - 2170.0
     - 0.05844
     - 2
     - Soluble aerosol (sodium chloride)
   * - ``NH42SO4``
     - 1770.0
     - 0.13214
     - 3
     - Soluble aerosol (ammonium sulfate)
   * - ``NH4HSO4``
     - 1780.0
     - 0.11511
     - 2
     - Soluble aerosol (ammonium bisulfate)
   * - ``soil``
     - 1220.0
     - --
     - 0
     - Insoluble aerosol

Species Classification
~~~~~~~~~~~~~~~~~~~~~~

**Water Species** (``H2O``): These represent the condensate phase. Water species have associated saturation vapor
pressure and latent heat properties required for phase change calculations.

.. The aliases ``water`` and ``agua`` are provided to enable multi-component testing with identical water species.

**Soluble Aerosols** (``NaCl``, ``NH42SO4``, ``NH4HSO4``): These species dissolve in water droplets and affect the equilibrium
vapor pressure through the Köhler effect (solution term). The ionization factor (van't Hoff factor) represents the number of
ions produced when the species dissociates in solution, which directly affects the strength of the solution effect on droplet
growth.

**Insoluble Aerosols** (``soil``): These species do not dissolve in water but can serve as cloud condensation nuclei (CCN) or
be incorporated into droplets. They affect droplet properties through their mass and volume but do not contribute to the
solution term in Köhler theory.

**Ice Nucleating Properties**: Both soluble and insoluble aerosol species can be marked as ice nucleating particles (INPs)
using the ``m_is_INP`` flag in the MaterialProperties class. INPs have the ability to catalyze ice formation, affecting the
freezing temperature of droplets containing them. The INAS-based freezing temperature initialization uses the total surface
area of all INP materials within a droplet to determine its freezing temperature following the Niemand et al. (2012) parameterization.

Multi-Species Configuration
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Water, and ice when cold processes are on, are always carried; ``species`` lists only
additional condensate species, and ``aerosols`` the aerosol materials, as space-separated lists:

.. code-block:: bash

   # One aerosol species
   super_droplets_moisture.aerosols = NH4HSO4

   # Several aerosol species
   super_droplets_moisture.aerosols = NH4HSO4 NaCl

Each species then requires its own distribution parameters for initialization and injection:

.. code-block:: bash

   # NH4HSO4 aerosol with log-normal radius distribution
   super_droplets_moisture.0.initial_aerosol_distribution_type_NH4HSO4 = "radius_log_normal"
   super_droplets_moisture.0.initial_aerosol_mean_radius_NH4HSO4 = 30.0e-9
   super_droplets_moisture.0.initial_aerosol_std_radius_NH4HSO4 = 0.247

   # NaCl aerosol with exponential mass distribution
   super_droplets_moisture.0.initial_aerosol_distribution_type_NaCl = "mass_exponential"
   super_droplets_moisture.0.initial_aerosol_mean_mass_NaCl = 1.0e-19
   super_droplets_moisture.0.initial_aerosol_max_mass_NaCl = 1.0e-18

Impact on Microphysics
~~~~~~~~~~~~~~~~~~~~~~

The choice of aerosol species affects several microphysical processes:

**Condensation/Evaporation**: Soluble aerosols reduce the equilibrium vapor pressure over a droplet (solution effect),
promoting condensation and inhibiting evaporation. The strength of this effect scales with the ionization factor and
aerosol mass.

**Activation**: Droplets containing soluble aerosols can activate (begin growing by condensation) at lower supersaturations
compared to pure water droplets of the same size.

**Sedimentation**: Different aerosol densities affect the effective density of cloud droplets, slightly modifying terminal
fall velocities for very small droplets where aerosol mass is comparable to water mass.

Inputs
------

All of the inputs below use the prefix ``super_droplets_moisture``, which is the
name of the particle container (``ERF_SuperDropletsMoist.H``).  Inputs that the
container inherits from the generic ERF particle container use the same prefix;
they are listed under :ref:`inputs-particles` for tracer particles and behave
the same way here.

Model configuration
~~~~~~~~~~~~~~~~~~~

These inputs select which processes the model includes and what it carries.
They are read by the moisture model itself (``ERF_SuperDropletsMoistInit.cpp``)
rather than by the particle container, but use the same prefix.

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **species**                                     | additional condensate species carried besides water, and | List of species names                            | none                                |
|                                                 | ice when cold processes are on.  Naming a species that   |                                                  |                                     |
|                                                 | is already modeled aborts the run, and at most five      |                                                  |                                     |
|                                                 | extra species may be given                               |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **aerosols**                                    | aerosol materials carried by the super-droplets          | List of species names                            | none                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **include_phase_change**                        | include condensation and evaporation                     | Boolean                                          | true                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **include_advection**                           | advect the super-droplets                                | Boolean                                          | true                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **include_coalescence**                         | include coalescence                                      | Boolean                                          | true                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **include_cold_processes**                      | include ice; adds ice to the species list                | Boolean                                          | true                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **distribution_type**                           | initialization of the particles                          | uniform                                          | uniform                             |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **radius_raindrop**                             | radius [m] above which a drop is counted as rain rather  | Real > 0                                         | 4.0e-5                              |
|                                                 | than cloud water                                         |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **rime_mass_ratio**                             | rime mass fraction above which a particle is treated as  | Real                                             | 0.3                                 |
|                                                 | rimed                                                    |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **kinematic_mode**                              | run with a prescribed flow field rather than a coupled   | Boolean                                          | false                               |
|                                                 | one                                                      |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **dimensionality**                              | dimensionality of the super-droplet dynamics             | one_d_z, two_d_xz, two_d_yz, three_d             | three_d                             |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **recycle_particles**                           | return deactivated particles to the domain instead of    | Boolean                                          | false                               |
|                                                 | dropping them                                            |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **num_substeps_phase_change**                   | sub-steps taken per time step for the phase-change       | Integer > 0                                      | 1                                   |
|                                                 | update                                                   |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **initial_phase_change_relaxation**             | relax the particles to an equilibrium size at            | Boolean                                          | false                               |
|                                                 | initialization                                           |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **initial_phase_change_relaxation_time**        | duration [s] of that relaxation                          | Real > 0                                         | 10.0                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **diagnostics_interval**                        | number of steps between writes of the distribution       | Integer > 0                                      | 1                                   |
|                                                 | diagnostics                                              |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

The species and aerosol names given here determine the per-material keys used by
the initialization and injection blocks below, and the ``qv_<species>`` and
``qc_<species>`` plotfile names.

Solver and time integration
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The condensational growth of each particle is an ODE in the droplet mass, solved
per particle per step.

The implicit Newton solve uses the larger of ``newton_solver_stol`` and the
particle arithmetic's machine epsilon as its relative step stopping criterion.
This avoids rejecting a physically resolved update when its remaining Newton
correction is at roundoff. Requesting a tolerance below machine epsilon does
not increase the arithmetic precision of the solve.

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **mass_change_ti_method**                       | time integrator for the mass-change ODE.  An             | backward_euler, crank_nicolson, dirk2, rk3bs,    | backward_euler                      |
|                                                 | unrecognized value aborts the run                        | rk4                                              |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **mass_change_cfl**                             | CFL-like limit on the mass-change sub-step               | Real > 0                                         | 1000.0                              |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **newton_solver_rtol**                          | relative tolerance of the Newton solve for the implicit  | Real > 0                                         | 1.0e-6                              |
|                                                 | integrators                                              |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **newton_solver_atol**                          | absolute tolerance of that solve                         | Real >= 0                                        | 1.0e-99 (0.0 in single precision)   |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **newton_solver_stol**                          | step tolerance of that solve                             | Real > 0                                         | 1.0e-12                             |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **newton_solver_maxits**                        | maximum Newton iterations per particle                   | Integer > 0                                      | 10                                  |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **mass_change_unconverged_log**                 | write a log entry for every particle whose mass-change   | Boolean                                          | false                               |
|                                                 | solve fails to converge                                  |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **mass_change_unconverged_log_filename**        | name of that log file                                    | String                                           | unconverged_superdroplets.log       |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Ventilation
~~~~~~~~~~~

The ventilation factor enhances the mass-change rate of a falling drop.  It
follows Bayley et al. (2025), Eq. 3, and is off by default.

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **mass_change_ventilation**                     | include the ventilation factor in the phase change       | Boolean                                          | false                               |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **ventilation_alpha1**                          | fit coefficient alpha_1                                  | Real                                             | 6.954e7                             |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **ventilation_beta1**                           | fit exponent beta_1                                      | Real                                             | 1.963                               |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **ventilation_alpha2**                          | fit coefficient alpha_2                                  | Real                                             | 1.069e3                             |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **ventilation_beta2**                           | fit exponent beta_2                                      | Real                                             | 0.702                               |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **ventilation_fcap**                            | upper bound applied to the ventilation factor            | Real > 0                                         | 20.0                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Coalescence
~~~~~~~~~~~

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **coalescence_kernel**                          | collision kernel used for coalescence.  An unrecognized  | sedimentation, golovin, Longs, Halls, geometric  | sedimentation                       |
|                                                 | value aborts the run.  Note that ``Longs`` and           |                                                  |                                     |
|                                                 | ``Halls`` are matched case-sensitively;                  |                                                  |                                     |
|                                                 | ``geometric`` is ``sedimentation`` with collision        |                                                  |                                     |
|                                                 | efficiency 1                                             |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **kernel_relative_velocity**                    | which relative velocity enters the kernel                | terminal_velocity, absolute_velocity,            | terminal_velocity                   |
|                                                 |                                                          | radial_velocity                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **include_brownian_coalescence**                | add the Brownian contribution to the kernel              | Boolean                                          | false                               |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **ice_aggregation_efficiency**                  | collection efficiency prefactor for ice-ice aggregation  | Real                                             | 0.1                                 |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **coalescence_bin_size**                        | size, in cells, of the bins within which candidate       | 3 Integers > 0                                   | 1 1 1                               |
|                                                 | collision pairs are drawn                                |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **terminal_velocity_model**                     | terminal-velocity model.  One value sets the water       | RogersYau, AtlasUlbrich, CloudRainShima,         | CloudRainShima IceBohm              |
|                                                 | model; a second, if given, sets the ice model.  Giving   | IceBohm                                          |                                     |
|                                                 | more than two values aborts the run                      |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Particle population and motion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **nucleate_particles**                          | create new super-droplets from the vapor field           | Boolean                                          | false                               |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **density_scaling**                             | scale the initial number density with the local air      | Boolean                                          | false                               |
|                                                 | density                                                  |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **place_randomly_in_cells**                     | place new particles at random positions within each cell | Boolean                                          | true                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **prescribed_advection**                        | move the particles with a prescribed vertical velocity   | Boolean                                          | false                               |
|                                                 | instead of the resolved flow                             |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **prescribed_w**                                | the prescribed updraft [m/s] used in that mode; a value  | Real                                             | 0.0                                 |
|                                                 | of zero selects a sinusoidal pulse instead of a constant |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **split_merge_amr**                             | split and merge particles as they cross AMR level        | Boolean                                          | false                               |
|                                                 | boundaries                                               |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **sigma0**                                      | width of the kernel that smooths the size-distribution   | Real > 0                                         | 0.62                                |
|                                                 | diagnostics, scaled by N^(-1/5) for N super-droplets     |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **advect_with_flow**                            | move the particles with the resolved flow                | Boolean                                          | true                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **advect_with_gravity**                         | let the particles settle at their terminal velocity      | Boolean                                          | true                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **wall_normal_interp**                          | MAC velocity interpolation scheme: ``linear``,           | linear, lagrange_3node_noslip,                   | linear                              |
|                                                 | ``lagrange_3node_noslip``, and                           | lagrange_3node_onesided, divfree_consistent      |                                     |
|                                                 | ``lagrange_3node_onesided`` act in the wall-adjacent     |                                                  |                                     |
|                                                 | cell, whereas ``divfree_consistent`` switches every      |                                                  |                                     |
|                                                 | velocity component across the whole domain to quadratic  |                                                  |                                     |
|                                                 | B-splines (exact :math:`\nabla\cdot\mathbf{U}=0` on      |                                                  |                                     |
|                                                 | uniform Cartesian grids only)                            |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **wall_tangential_interp**                      | tangential MAC velocity reconstruction in the wall       | ext_dir, foextrap, reflect_odd, divfree_noslip   | ext_dir (divfree_noslip when        |
|                                                 | half-cell adjacent to ``NoSlipWall`` or                  |                                                  | wall_normal_interp is               |
|                                                 | ``surface_layer`` (``foextrap`` aborts on moving         |                                                  | divfree_consistent)                 |
|                                                 | ``NoSlipWall``)                                          |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **advection_integrator**                        | trajectory time-stepping scheme on the frozen :math:`t^n`| forward_euler (or euler), rk2 (or midpoint)      | forward_euler                       |
|                                                 | velocity field                                           |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Deactivation and recycling
~~~~~~~~~~~~~~~~~~~~~~~~~~

A super-droplet whose multiplicity falls to zero, or that leaves the domain (for
example by reaching the ground), is deactivated rather than removed. With ``recycle_particles``, deactivated particles are
returned to the domain once they make up more than ``inactive_threshold`` of the
population.

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **inactive_threshold**                          | fraction of inactive particles above which they are      | Real > 0                                         | 0.01                                |
|                                                 | recycled (0.01 = 1%)                                     |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **write_inactive_plt**                          | include deactivated particles in the particle plotfiles  | Boolean                                          | false                               |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **recycle_xmin**, **recycle_xmax**              | x-bounds of the region into which recycled particles are | Real                                             | domain bounds                       |
|                                                 | returned                                                 |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **recycle_ymin**, **recycle_ymax**              | y-bounds of that region                                  | Real                                             | domain bounds                       |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **recycle_zmin**, **recycle_zmax**              | z-bounds of that region                                  | Real                                             | domain bounds                       |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Particle recycling is a mechanism to maintain a relatively constant number of super-droplets in the simulation by reactivating
deactivated particles. When super-droplets evaporate completely or fall below a multiplicity threshold, they are deactivated
rather than removed from the simulation. Recycling allows these inactive particles to be reintroduced with new attributes,
which is particularly useful for maintaining statistical convergence in long-running simulations or simulations with strong
sedimentation.

Recycling Mechanism
^^^^^^^^^^^^^^^^^^^

When ``recycle_particles`` is enabled, the model tracks the fraction of deactivated super-droplets. Once this fraction exceeds
the ``inactive_threshold`` (default 1%), the recycling process is triggered:

1. **Selection**: Inactive super-droplets are identified as candidates for recycling.

2. **Repositioning**: Selected particles are repositioned within the domain. The new positions are sampled from the original
   initialization distribution. If a recycling bounding box is specified (``recycle_xmin`` through ``recycle_zmax``), particles
   are constrained to this region; otherwise, the entire domain is used.

3. **Attribute Resampling**: Particle attributes (species masses, aerosol masses) are resampled from the original initialization
   distributions to maintain the prescribed size and composition distributions.

4. **Multiplicity Reset**: Multiplicities are reset based on the original initialization parameters to represent the appropriate
   number of physical droplets.

5. **Reactivation**: The recycled super-droplets are marked as active and reintroduced into the simulation.

This approach maintains computational efficiency by reusing particle memory rather than deallocating and reallocating particles,
while preserving the statistical properties of the particle population.

Use cases
^^^^^^^^^

Particle recycling is particularly beneficial for:

- **Sedimentation-dominated flows**: Where particles continuously fall out of the domain and need to be replenished at the top
- **Long-time simulations**: To maintain statistical convergence without accumulating large numbers of inactive particles
- **Boundary layer simulations**: Where particles entering from one boundary can be recycled to maintain a quasi-steady state

Example
^^^^^^^

.. code-block:: bash

   # Enable recycling when 1% of particles become inactive
   super_droplets_moisture.recycle_particles = true
   super_droplets_moisture.inactive_threshold = 0.01

   # Constrain recycled particles to upper portion of domain
   super_droplets_moisture.recycle_xmin = 0.0
   super_droplets_moisture.recycle_xmax = 20000.0
   super_droplets_moisture.recycle_ymin = 0.0
   super_droplets_moisture.recycle_ymax = 400.0
   super_droplets_moisture.recycle_zmin = 8000.0
   super_droplets_moisture.recycle_zmax = 10000.0

Diagnostics
~~~~~~~~~~~

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **distribution_grid_size**                      | number of points in the one-dimensional radius grid on   | Integer > 0                                      | 100                                 |
|                                                 | which size distributions are accumulated                 |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **distribution_rmin**                           | smallest radius [m] of that grid.  Read only when built  | Real > 0                                         | 1.0e-6                              |
|                                                 | with ``ERF_USE_ML_UPHYS_DIAGNOSTICS``                    |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **distribution_rmax**                           | largest radius [m] of that grid.  Read only when built   | Real > 0                                         | 5.0e-3                              |
|                                                 | with ``ERF_USE_ML_UPHYS_DIAGNOSTICS``                    |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Local droplet size distribution probes
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A named probe counts liquid droplets inside a fixed sampling volume. It writes
one whitespace-delimited file, ``<name>.dsd``, in the run directory: one row per
sampled time. It needs SDM but not the optional ML diagnostics build or particle
plotfiles. No probe runs unless named. For example, for a 2 x 2 x 1 meter chamber:

::

   super_droplets_moisture.dsd_probe_names    = S03 CellA
   super_droplets_moisture.dsd_probe_interval = 40

   super_droplets_moisture.S03.center       = 1.0 1.0 0.5
   super_droplets_moisture.S03.side_lengths = 0.125
   super_droplets_moisture.S03.rmin         = 0
   super_droplets_moisture.S03.rmax         = 50.e-6
   super_droplets_moisture.S03.nbins        = 50

   super_droplets_moisture.CellA.cell       = 4 4 4
   super_droplets_moisture.CellA.r_edges    = 0 2.e-6 5.e-6 10.e-6 20.e-6
   super_droplets_moisture.CellA.write_mass = true

Give **one** geometry per probe: ``cell`` is a level-0 cell index (including
its refined descendants); ``box_lo`` and ``box_hi`` are opposite corners in physical
model coordinates; or give ``center`` and ``side_lengths`` (one length for a cube,
three for a cuboid). Boxes include the lower but not the upper faces. Each owned
particle is tested at its position, without deposition or interpolation. On a
terrain-fitted mesh, box heights are physical, not computational or above ground.
The normalizing volume is the **full** box volume, not clipped to the terrain; put
the whole box in the air for an air-volume concentration. An indexed cell uses
its physical volume, including its local layer thickness.

Specify strictly increasing ``r_edges``, or ``rmin``, ``rmax``, ``nbins`` and
``spacing`` (``linear``, the default, or ``log`` with positive ``rmin``). All
lengths and radii are in meters. Only active particles with positive liquid H2O
mass contribute. Radius is the liquid-water-equivalent radius
:math:`r=(3m_w/(4\pi\rho_w))^{1/3}`, not the diameter or total wet radius
including aerosol and ice. Out-of-range radii are omitted.

The header lists the edges and column units. After time in seconds, column
:math:`N_b=\sum_{r_b\le r<r_{b+1}}\xi/V` is physical droplet number per cubic
meter **in** bin :math:`b` (multiplicity :math:`\xi`, sample volume :math:`V`).
Optional mass columns follow the number columns and contain :math:`\sum\xi m_w/V`
in kg per cubic meter. Empty bins are zero. Divide by the linear or logarithmic
bin width for a differential spectrum.

The interval is in coarse timesteps (default 1), independent of
``super_droplets_moisture.diagnostics_interval``. At a fixed timestep of 0.025 s,
the example samples at 1 Hz. Set ``diagnostics_interval`` to ``0`` for probes
without the usual whole-domain distribution files. A fresh run samples step 0;
a restart preserves rows before the checkpoint time and replaces later rows,
rejecting an incompatible header. A new probe name starts a new series.

.. _sec:SuperDropletInitialization:

Initialization blocks
~~~~~~~~~~~~~~~~~~~~~

The initial particle population is described by one or more numbered blocks.
``super_droplets_moisture.num_initializations`` sets how many there are, and
block ``i`` is read under the prefix ``super_droplets_moisture.<i>`` for
``i = 0 ... num_initializations-1``. A block-specific value overrides the same
key under ``super_droplets_moisture``; otherwise that common value is used.

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **num_initializations**                         | how many initialization blocks are read                  | Integer >= 0                                     | 1                                   |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **<i>.initial_distribution_type**               | shape of the seeded region                               | uniform, bubble                                  | uniform                             |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **<i>.initial_particles_per_cell**              | super-droplets created per cell in that region           | Integer > 0                                      | set from the number density         |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **particle_box_lo**, **particle_box_hi**        | corners of the seeded box; read when                     | 3 Reals                                          | domain corners                      |
|                                                 | ``initial_distribution_type`` = ``uniform``              |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **particle_bubble_center**,                     | center and radii of the seeded bubble; read when         | 3 Reals                                          | none                                |
| **particle_bubble_radius**                      | ``initial_distribution_type`` = ``bubble``               |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **initial_number_density**                      | number density of real droplets represented              | Real > 0                                         | none                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **initial_super_droplet_density**               | number density of super-droplets used to represent them  | Real > 0                                         | none                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **maximum_multiplicity**                        | cap on the multiplicity assigned to a super-droplet      | Real > 0                                         | none                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **multiplicity_type**                           | how multiplicity is distributed across the population    | sampled, constant                                | sampled                             |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **ice_apparent_density**                        | apparent density [kg/m^3] used for ice particles         | Real > 0                                         | none                                |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Each material has its own size or mass distribution. For example,
``initial_species_distribution_type_<species> = mass_constant`` uses
``initial_species_mean_mass_<species>`` in kg per real droplet, not per
super-droplet. Other supported distributions are ``mass_exponential``,
``radius_log_normal``, and ``radius_lognormal_autorange``. Their parameters use
the same prefix with ``min_mass``, ``max_mass``, ``min_radius``, ``mean_radius``,
or ``max_radius`` in place of ``mean_mass``, as appropriate. Radii are in meters.
For log-normal radii, specify either ``initial_species_std_radius_<species>``
(the standard deviation of log radius) or
``initial_species_geomstd_radius_<species>`` (the geometric standard deviation),
not both. Aerosols use ``initial_aerosol_`` in place of ``initial_species_``.
Material names must match the configured species and aerosol names.

Injection blocks
~~~~~~~~~~~~~~~~

The SDM implementation supports runtime injection of super-droplets from specified sources. This feature enables simulation
of scenarios such as cloud seeding, aerosol injection, or particle sources at boundaries. Multiple injection sources can be
configured, each with its own spatial distribution, timing, and particle properties.

Particle injection creates new super-droplets at regular intervals during the simulation. Each injection source is defined
by a spatial region (uniform box or ellipsoidal bubble), temporal window (start and stop times), injection rate, and particle
attribute distributions. The injection region can optionally move with a prescribed velocity to simulate moving sources.

``super_droplets_moisture.num_injections`` sets how many injection blocks are
read, and block ``i`` uses the prefix ``super_droplets_moisture.injection.<i>``.
Block-specific values override common injection values under
``super_droplets_moisture.injection``. The rate is a volumetric number source
within the injection region, not a total particle count per second for the domain.
The region may lie inside fine coverage or span a coarse/fine boundary;
particles are injected once and then assigned to their finest available level.

+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| Parameter                                       | Definition                                               | Acceptable Values                                | Default                             |
+=================================================+==========================================================+==================================================+=====================================+
| **num_injections**                              | how many injection blocks are read                       | Integer >= 0                                     | 0                                   |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **rate**                                        | real-droplet number source [m^-3 s^-1]                   | Real > 0                                         | 0 (no injection)                    |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **sd_rate**                                     | super-droplet number source [m^-3 s^-1]                  | Real > 0                                         | derived from rate and multiplicity  |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **min_multiplicity**                            | target minimum multiplicity in per-box injection mode    | Real > 0                                         | 100                                 |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **t_start**, **t_stop**                         | simulation times [s] between which injection is active   | Real                                             | whole run                           |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **domain_velocity**                             | translation velocity [m/s] of the injection region       | 3 Reals                                          | 0.0 0.0 0.0                         |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+
| **fractional_tol**                              | tolerance used when converting a fractional injection    | Real > 0                                         | 1.0e-3                              |
|                                                 | count into whole particles                               |                                                  |                                     |
+-------------------------------------------------+----------------------------------------------------------+--------------------------------------------------+-------------------------------------+

Within an injection block, use ``distribution_type = uniform`` for a box
specified by ``particle_box_lo`` and ``particle_box_hi``, or ``bubble`` with
``particle_bubble_center`` and ``particle_bubble_radius``. Material distribution
keys follow the initialization pattern without ``initial_``; for example,
``species_distribution_type_<species>`` and ``species_mean_mass_<species>``.

Specifying ``particles_per_cell`` selects per-cell injection. Otherwise, ERF
accumulates a super-droplet count over the injection region using ``sd_rate``
or ``rate / min_multiplicity``. If both are explicitly specified, the smaller
super-droplet rate is used. Physical-particle counts and integer multiplicities
are accumulated or rounded according to the selected mode, so low rates need
not produce an injection event every time step. Include the actual represented
injected mass in conservation diagnostics rather than assuming a continuously
realized source at every step.

Example
^^^^^^^

The following example demonstrates injection configuration with three sources: two uniform box regions with opposing velocities,
and one stationary bubble region with temporal control:

.. code-block:: bash

   super_droplets_moisture.num_injections = 3

   # Moving box injection from left
   super_droplets_moisture.injection.0.distribution_type = "uniform"
   super_droplets_moisture.injection.0.particle_box_lo = 1000.0 0.0 5000.0
   super_droplets_moisture.injection.0.particle_box_hi = 1400.0 400.0 5400.0
   super_droplets_moisture.injection.0.domain_velocity = 18.0 0.0 0.0
   super_droplets_moisture.injection.0.rate = 2.0e6
   super_droplets_moisture.injection.0.particles_per_cell = 8
   super_droplets_moisture.injection.0.aerosol_distribution_type_NaCl = "mass_exponential"
   super_droplets_moisture.injection.0.aerosol_mean_mass_NaCl = 1.0e-19

   # Time-limited box injection from right
   super_droplets_moisture.injection.1.distribution_type = "uniform"
   super_droplets_moisture.injection.1.particle_box_lo = 16000.0 0.0 4000.0
   super_droplets_moisture.injection.1.particle_box_hi = 16400.0 400.0 4400.0
   super_droplets_moisture.injection.1.domain_velocity = -18.0 0.0 0.0
   super_droplets_moisture.injection.1.t_start = 200.0
   super_droplets_moisture.injection.1.t_stop = 600.0
   super_droplets_moisture.injection.1.rate = 2.0e7
   super_droplets_moisture.injection.1.particles_per_cell = 32

   # Stationary bubble injection (early times only)
   super_droplets_moisture.injection.2.distribution_type = "bubble"
   super_droplets_moisture.injection.2.particle_bubble_center = 10000.0 0.0 2000.0
   super_droplets_moisture.injection.2.particle_bubble_radius = 2000.0 400.0 2000.0
   super_droplets_moisture.injection.2.t_start = 0.0
   super_droplets_moisture.injection.2.t_stop = 200.0
   super_droplets_moisture.injection.2.rate = 5.0e6
   super_droplets_moisture.injection.2.particles_per_cell = 16

Output Files
------------

The super-droplet method generates several types of output files in addition to the standard AMReX plot files and particle output files.

Particle Plot Files
~~~~~~~~~~~~~~~~~~~

Super-droplet data is written to AMReX particle plot files at regular intervals (controlled by the main ERF output settings). These files contain all particle attributes including position, velocity, mass, radius, multiplicity, and species/aerosol masses. The particle files can be visualized and analyzed using standard AMReX visualization tools.

Inactive Particle Plot Files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When ``write_inactive_plt`` is enabled, deactivated (inactive) super-droplets are written to separate plot file directories named ``deac_SD_NNNNN`` where ``NNNNN`` is the timestep number. These files allow tracking of particles that have been deactivated due to evaporation or other processes. Each output includes both a dummy Eulerian field and the particle data in a standard AMReX plot file format.

Droplet Size Distribution Files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The model can output droplet size distribution (DSD) data in two formats:

**Kernel-Smoothed Distributions** (``super_droplets_moisture_g_lnR_NNNNN.txt``):

These text files contain kernel-smoothed mass distributions as a function of the natural logarithm of droplet radius. The files are written at intervals specified by ``diagnostics_interval`` and contain multiple columns:

- Column 1: Droplet radius :math:`R` (m)
- Column 2: Mass-weighted distribution :math:`g_m(\ln R)` (kg/m\ :sup:`3`)
- Columns 3+: Mass distributions for individual aerosol species (if present)

The kernel-smoothed distribution is computed using:

.. math::
   g_m(\ln R) = \sum_{i=1}^{N_s} \gamma_{ker} \xi_i m_i \exp\left(-\lambda_{ker} (\ln R - \ln R_i)^2\right)

where:
- :math:`g_m(\ln R)` is the mass-weighted size distribution
- :math:`\gamma_{ker}` is a normalization factor for the kernel
- :math:`\lambda_{ker}` is the kernel width parameter related to :math:`\sigma_0`
- :math:`\xi_i` is the multiplicity of super-droplet i
- :math:`m_i` is the mass of a single droplet represented by super-droplet i
- :math:`R_i` is the radius of droplet i

where the kernel width is controlled by ``sigma0``.

**Binned Distributions** (available with ``ERF_USE_ML_UPHYS_DIAGNOSTICS``):

When compiled with machine learning diagnostics enabled, binned distributions are written to both text and plot file formats:

- ``super_droplets_moisture_binned_dsd_NNNNN.txt``: Domain-integrated binned distributions with columns for radius, mass distribution :math:`g_m(\ln R)`, and number distribution :math:`g_n(\ln R)`.

- ``super_droplets_moisture_binned_dsd_mass_NNNNN/`` and ``super_droplets_moisture_binned_dsd_number_NNNNN/``: AMReX plot file directories containing cell-wise binned mass and number distributions. These files allow spatial analysis of the droplet size distribution.

The binned distributions divide the radius range from ``distribution_rmin`` to ``distribution_rmax`` into ``distribution_grid_size`` bins with logarithmic spacing. The distributions are normalized by cell volume and bin width :math:`d\ln R`.

Unconverged Particle Log
~~~~~~~~~~~~~~~~~~~~~~~~

When ``mass_change_unconverged_log`` is enabled (CPU only), particles that fail to converge during the phase change time integration are logged to the file specified by ``mass_change_unconverged_log_filename`` (default: ``unconverged_superdroplets.log``). This file helps diagnose numerical issues with the condensation/evaporation solver and can be used to tune solver tolerances.

Examples and Test Cases
-----------------------

The ERF repository includes several test cases and examples demonstrating SDM capabilities. These cases provide templates
for configuring SDM simulations and serve as verification benchmarks.

Idealized Test Cases
~~~~~~~~~~~~~~~~~~~~

Source terms for all of these tests are located in ``Source/Prob``.

**SDM_Bubble2D_Adv**: 2D advection test of a moist bubble with super-droplets. Tests particle advection with the flow field
and basic particle dynamics without coalescence or phase change.
Inputs located in ``Tests/test_files/SDM_Bubble2D_Adv/``.

**SDM_Bubble2D_Adv_InitSampling**: Similar to SDM_Bubble2D_Adv but demonstrates sampling-based multiplicity assignment for
improved representation of the size distribution.
Inputs located in ``Tests/test_files/SDM_Bubble2D_Adv_InitSampling/``.

**SDM_Bubble2D_Adv_wInjection**: 2D moist bubble with runtime particle injection. Demonstrates injection configuration with
moving injection domains.
Inputs located in ``Tests/test_files/SDM_Bubble2D_Adv_wInjection/``.

**SDM_Bubble2D_Adv_TfzINAS**: Tests the INAS-based freezing temperature initialization for superdroplets. Demonstrates
proper initialization of freezing temperatures based on the Niemand et al. (2012) parameterization, with INP surface area
derived from aerosol masses. Located in ``Tests/test_files/SDM_Bubble2D_Adv_TfzINAS/``.

**SDM_Box3D_Cond**: 3D box test for condensation/evaporation processes. Tests phase change physics with fixed environmental
conditions.
Inputs located in ``Tests/test_files/SDM_Box3D_Cond/``.

**SDM_Box3D_VTerm**: 3D box test for terminal velocity and sedimentation. Tests gravitational settling with various terminal
velocity formulations.
Inputs located in ``Tests/test_files/SDM_Box3D_VTerm/``.

**SDM_Box3D_Recycling**: 3D box test demonstrating particle recycling at domain boundaries. Shows how to maintain particle
population during sedimentation.
Inputs located in ``Tests/test_files/SDM_Box3D_Recycling/``.

**SDM_MultiSpecies_Bubble2D**: 2D moist bubble with multiple aerosol species. Demonstrates multi-component configuration.
Inputs located in ``Tests/test_files/SDM_MultiSpecies_Bubble2D/``.

Realistic Test Cases
~~~~~~~~~~~~~~~~~~~~

**SDM_RICO3D**: 3D simulation of the Rain In Cumulus Over the Ocean (RICO) case, a precipitating shallow cumulus benchmark.
Tests full SDM microphysics including condensation, coalescence, and sedimentation in a realistic cloud environment.
Source files located in ``Source/Prob/ERF*RICO3D.H``.
Inputs with NH4HSO4 aerosol located in  ``Tests/test_files/SDM_RICO3D/``.

**SDM_RICO3D_InitSampling**: RICO case with sampling-based initialization for improved size distribution representation.
Source files located in ``Source/Prob/ERF*SDM_RICO3D.H``.
Inputs located in ``Tests/test_files/SDM_RICO3D_InitSampling/``.

**SDM_Congestus3D**: 3D simulation of congestus clouds, testing SDM in a deeper convective environment.
Source files located in ``Source/Prob/ERF*SDM_Congestus3D.H``.
Inputs located in ``Tests/test_files/SDM_Congestus3D/``.

Example Problems
~~~~~~~~~~~~~~~~

**Moist Bubble with Multi-Injection**: ``Exec/RegTests/Bubble/`` contains multiple inputs files for different microphysics models,
the ``inputs_BF02_moist_bubble_SDM_multi_injections_unimodal_NaCl`` demonstrates SDM a complex injection setup with three injection sources:
two moving box regions with opposing velocities and one time-limited bubble injection. This example is useful for understanding injection
configuration and moving source regions.

**RICO DevTest**: ``Exec/CanonicalTests/RICO/`` contains multiple input files for the RICO case with different microphysics models,
including SDM configurations with various aerosol species (``inputs_SDM``).

**Temperature Source Tests**: ``Exec/RegTests/SDM_Congestus3D`` and ``Exec/RegTests/SineMassFlux``
include SDM configurations for testing particle behavior with prescribed temperature and mass flux forcing.

Verification
~~~~~~~~~~~~

Many test cases include gold files (reference solutions) in ``Tests/ERFGoldFiles/`` for automated verification. When running
with CTest, results are automatically compared against these gold files to ensure numerical consistency.

References
----------

- Shima, S., K. Kusano, A. Kawano, T. Sugiyama, and S. Kawahara, 2009: The super-droplet method for the numerical
  simulation of clouds and precipitation: A particle-based and probabilistic microphysics model coupled with a
  non-hydrostatic model. Q. J. R. Meteorol. Soc., 135: 1307-1320.

- Shima, S., Y. Sato, A. Hashimoto, and R. Misumi, 2020: Predicting the morphology of ice particles in deep convection
  using the super-droplet method: development and evaluation of SCALE-SDM 0.2.5-2.2.0, -2.2.1, and -2.2.2. Geosci. Model
  Dev., 13: 4107-4157, https://doi.org/10.5194/gmd-13-4107-2020.

- Böhm, J. P., 1989: A general equation for the terminal fall speed of solid hydrometeors. J. Atmos. Sci., 46: 2419-2427.

- Böhm, J. P., 1992: A general hydrodynamic theory for mixed-phase microphysics. Part I: Drag and fall speed of
  hydrometeors. Atmos. Res., 27: 253-274.

- Böhm, J. P., 1999: Revision and clarification of "A general hydrodynamic theory for mixed-phase microphysics".
  Atmos. Res., 52: 167-176.

- Beard, K. V., 1976: Terminal velocity and shape of cloud and precipitation drops aloft. J. Atmos. Sci., 33:
  851-864, https://doi.org/10.1175/1520-0469(1976)033<0851:TVASOC>2.0.CO;2.

- Gunn, R., and G. D. Kinzer, 1949: The terminal velocity of fall for water droplets in stagnant air. J. Meteorol.,
  6: 243-248, https://doi.org/10.1175/1520-0469(1949)006<0243:TTVOFF>2.0.CO;2.

- Niemand, M., O. Möhler, B. Vogel, H. Vogel, C. Hoose, P. Connolly, H. Klein, H. Bingemer, P. DeMott, J. Skrotzki, and T. Leisner, 2012:
  A particle-surface-area-based parameterization of immersion freezing on desert dust particles. J. Atmos. Sci., 69: 3077-3092,
  https://doi.org/10.1175/JAS-D-11-0249.1.

- Seifert, A., and K. D. Beheng, 2006: A two-moment cloud microphysics parameterization for mixed-phase clouds.
  Part 1: Model description. Meteorol. Atmos. Phys., 92: 45-66, https://doi.org/10.1007/s00703-005-0112-4.

- Mitra, S. K., O. Vohl, M. Ahr, and H. R. Pruppacher, 1990: A wind tunnel and theoretical study of the melting
  behavior of atmospheric ice particles. IV: Experiment and theory for snow flakes. J. Atmos. Sci., 47: 584-591,
  https://doi.org/10.1175/1520-0469(1990)047<0584:AWTATS>2.0.CO;2.

- Frick, C., A. Seifert, and H. Wernli, 2013: A bulk parametrization of melting snowflakes with explicit liquid
  water fraction for the COSMO model. Geosci. Model Dev., 6: 1925-1939, https://doi.org/10.5194/gmd-6-1925-2013.
