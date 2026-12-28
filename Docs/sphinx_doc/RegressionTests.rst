
.. _RegressionTests:

Regression Tests
================

This page covers complete ERF regression cases. For focused GoogleTest cases,
see :ref:`UnitTests`.

ERF runs a set of CMake regression tests on every pull request. These tests use
the AMReX version in the ERF submodule. Nightly GNU Make tests use an AMReX
build configured for the nightly environment.

Results from the nightly CPU tests can be found here: `CPU tests`_

Results from the nightly GPU tests can be found here: `GPU tests`_

.. _`CPU tests`: https://ccse.lbl.gov/pub/RegressionTesting1/ERF

.. _`GPU tests`: https://ccse.lbl.gov/pub/GpuRegressionTesting/ERF

The following problems are currently tested in the CI:

+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| Test                          | nx ny nz | xbc      | ybc      | zbc        | Ext   | Other                           |
+===============================+==========+==========+==========+============+=======+=================================+
| Bubble_Density_Current        | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | moist bubble                    |
|                               |          | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| AnelasticWallDiffusion_X/Y/Z  | 8 12 17  |NoSlipWall|NoSlipWall| NoSlipWall | None  | rotated stationary linear-theta |
|                               |          |          |          |            |       | wall-diffusion tests            |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ImmersedLES2LevAverageDown    | 16 8  20 | Periodic | Periodic | NoSlipWall | None  | two-level immersed LES; coarse  |
| (and _Plain)                  |          |          |          | SlipWall   |       | cells vs fluid-mass fine average|
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ImmersedLES2LevHeatBalance    | 16 8  20 | Periodic | Periodic | NoSlipWall | None  | two-level immersed LES, patch   |
| (and _Freeze, _LogLaw)        |          |          |          | SlipWall   |       | edges cross the surface; mean   |
|                               |          |          |          |            |       | theta holds (implicit proj.)    |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ImmersedForm7Equivalence      | 8 8 50   | Periodic | Periodic | MOST       | None  | neutral k-eqn ABL: fraction-    |
| (and _Legacy)                 | 8 8 52   |          |          | SlipWall   |       | stress law over a face-aligned  |
|                               |          |          |          |            |       | immersed plane vs flat ground   |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| CouetteFlow_x                 | 32 4  16 | Periodic | Periodic | NoSlipWall | None  | inhomogeneous                   |
|                               |          |          |          | NoSlipWall |       | bc at zhi (u = 2)               |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| CouetteFlow_y                 | 4 32  16 | Periodic | Periodic | NoSlipWall | None  | inhomogeneous                   |
|                               |          |          |          | NoSlipWall |       | bc at zhi (v = 2)               |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| CouetteFlow_ImplicitCF        | 4 4 32   | Periodic | Periodic | NoSlipWall | None  | two levels: fine patch over the |
|                               |          |          |          | NoSlipWall |       | lower half; implicit vertical   |
|                               |          |          |          |            |       | diffusion closed at the c/f bdy |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| MoistDiffusion_ImplicitCF     | 4 4 32   | Periodic | Periodic | SlipWall   | None  | as CouetteFlow_ImplicitCF, for  |
|                               |          |          |          | SlipWall   |       | the implicit moisture solve     |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| TwoWay_FourLevels_PartialDepth| 40 28 40 | Periodic | Periodic | SlipWall   | None  | four levels, two-way coupling;  |
|                               |          |          |          | SlipWall   |       | levels 1 and 2 are made from    |
|                               |          |          |          |            |       | scratch twice (iterate_grids)   |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent                | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |          | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2          | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | terrain_type = StaticFittedMesh |
|                               |          | Outflow  |          | SlipWall   |       | uses zlevels                    |
|                               |          | Outflow  |          | SlipWall   |       | detJ = 2 everywhere             |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2_nosub    | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | terrain_type = StaticFittedMesh |
|                               |          | Outflow  |          | SlipWall   |       | uses zlevels                    |
|                               |          |          |          |            |       | detJ = 2 everywhere             |
|                               |          |          |          |            |       | no substepping                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2_MT       | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | terrain_type = MovingFittedMesh |
|                               |          | Outflow  |          | SlipWall   |       | uses zlevels                    |
|                               |          | Outflow  |          | SlipWall   |       | detJ = 2 everywhere             |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| SubstepVerlet_WoABubble       | 100 4 50 | SlipWall | Periodic | SlipWall   | None  | dry bubble over a WoA hill,     |
|                               |          | SlipWall |          | SlipWall   |       | terrain_type = StaticFittedMesh |
|                               |          |          |          |            |       | erf.substep_verlet = true       |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral                   | 4 4 400  | Periodic | Periodic | NoSlipWall | Geo   | +Coriolis                       |
|                               |          |          |          | SlipWall   |       | +gravity                        |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexAdvecting     | 48 48  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexStationary    | 48 48  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| MSF_NoSub_IsentropicVortexAdv | 48 48  4 | Periodic | Periodic | SlipWall   | None  | tests map factors               |
|                               |          |          |          | SlipWall   |       | without substepping             |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| MSF_Sub_IsentropicVortexAdv   | 48 48  4 | Periodic | Periodic | SlipWall   | None  | tests map factors               |
|                               |          |          |          | SlipWall   |       | with substepping                |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| PoiseuilleFlow_x              | 32 4  16 | Periodic | Periodic | NoSlipWall | GradP |                                 |
|                               |          |          |          | NoSlipWall | in x  |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| PoiseuilleFlow_y              | 4 32  16 | Periodic | Periodic | NoSlipWall | GradP |                                 |
|                               |          |          |          | NoSlipWall | in y  |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| RayleighDamping               | 64  4 64 | Periodic | Periodic | SlipWall   | None  | Rayleigh damping                |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvectionUniformU       | 64 64  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvectionShearedU       | 64  4 64 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order2          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Centered_2nd"                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order3          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Upwind_3rd"                    |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order4          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Centered_4th"                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order5          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Upwind_5th"                    |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order6          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Centered_6th"                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarDiffusionGaussian       | 16 16 16 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarDiffusionSine           | 16 16  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvecting          | 16 16 16 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvectingDiffusing | 16 16 16 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ParticleAdvect_AMR1_box       | 128 4 32 | Inflow   | Periodic | SlipWall   | None  | particle advection, 1 AMR level |
|                               |          | Outflow  |          | SlipWall   |       | static box tagging, partial z   |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ParticleAdvect_AMR1_pcount    | 128 4 32 | Inflow   | Periodic | SlipWall   | None  | particle advection, 1 AMR level |
|                               |          | Outflow  |          | SlipWall   |       | particle-count tagging          |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ParticleAdvect_AMR2_pcount    | 128 4 32 | Inflow   | Periodic | SlipWall   | None  | particle advection, 2 AMR levels|
|                               |          | Outflow  |          | SlipWall   |       | particle-count tagging          |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+

while the following tests are run nightly:

+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Test                          | nx ny nz    | xbc      | ybc      | zbc        | Ext   | Other                           |
+===============================+=============+==========+==========+============+=======+=================================+
| ABL-Deardorff                 | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-Deardorff-OMP             | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-MOST                      | 64 64 64    | Periodic | Periodic | SurfLay    | None  | LES with MOST bc                |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-MOST-OMP                  | 64 64 64    | Periodic | Periodic | SurfLay    | None  | LES with MOST bc                |
|                               |             |          |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-MYNN                      | 2  2  64    | Periodic | Periodic | SurfLay    | None  | MYNN2.5 Model                   |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-Smag                      | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-Smag-OMP                  | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Bomex                         | 32 32 100   | Periodic | Periodic | SurfLay    | None  | Kessler_NoRain                  |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Bubble_Kessler                | 100 4 100   | SlipWall | Periodic | SlipWall   | None  | Kessler                         |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Bubble_Kessler_NoRain         | 200 4 100   | SlipWall | Periodic | SlipWall   | None  | Kessler_NoRain                  |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent                | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent-OMP            | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_Terrain        | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | terrain_type = StaticFittedMesh |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_Terrain-OMP    | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | terrain_type = StaticFittedMesh |
|                               |             | Outflow  |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_anelastic      | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | anelastic                       |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2          | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | uses z_levels                   |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_custom            | 12 10 400   | Periodic | Periodic | NoSlipWall | Geo   | custom init                     |
|                               |             |          |          | SlipWall   | Cor   |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_ideal             | 12 10 400   | Periodic | Periodic | NoSlipWall | Geo   | init from ideal                 |
|                               |             |          |          | SlipWall   | Cor   | wrfinput file                   |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_input_sounding    | 4 4 400     | Periodic | Periodic | NoSlipWall | Geo   | init from                       |
|                               |             |          |          | SlipWall   | Cor   | input_sounding                  |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_restart           | 4 4 400     | Periodic | Periodic | NoSlipWall | Geo   | restart test                    |
|                               |             |          |          | SlipWall   | Cor   |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexAdvecting     | 48 48  4    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexStationary    | 48 48  4    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| MetGrid                       | 140 80 100  | Outflow  | Outflow  | SurfLay    | None  | init from                       |
|                               |             |          |          | SlipWall   |       | metgrid file                    |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| MovingTerrain_nosub           | 40  8  79   | Periodic | Periodic | SlipWall   | None  | terrain_type = MovingFittedMesh |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| NoahMP_Ideal                  | 4  4  32    | Periodic | Periodic | SurfLay    | None  | Noah-MP land model, init from   |
|                               |             |          |          | SlipWall   |       | input_sounding                  |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ParticlesOverWoA              | 256 8  64   | Inflow   | Periodic | SlipWall   | None  | particle                        |
|                               |             | Outflow  |          | SlipWall   |       | advection                       |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvecDiffDoubleDen      | 32 32 32    | Periodic | Periodic | SlipWall   | None  | Density = 2                     |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvecDiffUniformU       | 32 32 32    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvecting          | 64 64 64    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvDiffDoubleDen   | 64 64 64    | Periodic | Periodic | SlipWall   | None  | Density = 2                     |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TurbulentInflow               | 64 16 32    | Inflow   | Periodic | SurfLay    | None  | LES                             |
|                               |             | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TurbulentInflow_anelastic     | 64 16 32    | Inflow   | Periodic | SurfLay    | None  | LES                             |
|                               |             | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test                      | 200 200 176 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-OMP                  | 200 200 176 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test_restart              | 200 200 176 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-RRTMGP+NOAHMP        | 100 100  79 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       | uses RRTMGP+NOAHMP              |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-RRTMGP+SLM           | 100 100  79 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       | uses RRTMGP+SLM                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-ML_Interp            | 100 100  79 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput;             |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       | max_level=1                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+

More details about the CI tests are given below.

Scalar Advection by Uniform Flow in XY Plane
------------------------------------------------
This tests scalar advection with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarAdvectionUniformU`_

.. _`Tests/test_files/ScalarAdvectionUniformU`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarAdvectionUniformU

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a2| image:: figures/tests/scalar_advec_uniform_u_start.png
        :width: 200

.. |b2| image:: figures/tests/scalar_advec_uniform_u_end.png
        :width: 200

.. _fig:scalar_advection_uniform_u:

.. table:: X-Y slice of a 2-d cylindrical blob in a uniform velocity field (10,5,0)

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a2|                         |                        |b2|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps.                  |
   +-----------------------------------------------------+------------------------------------------------------+

Scalar Advection by Sheared Flow
------------------------------------------------
This tests scalar advection with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarAdvectionShearedU`_

.. _`Tests/test_files/ScalarAdvectionShearedU`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarAdvectionShearedU

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a3| image:: figures/tests/scalar_advec_sheared_u_start.png
        :width: 200

.. |b3| image:: figures/tests/scalar_advec_sheared_u_end.png
        :width: 200

.. _fig:scalar_advection_sheared_u:

.. table:: X-Z slice of a 2-d cylindrical blob in a uniform shearing velocity field (8 log( (z+z0)/z0 ) / log ( (zref+z0)/z0 )
   with z0 = 0.1 and zref = 80 in a triply periodic domain 8x8x8

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a3|                         |                        |b3|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 80 steps                   |
   +-----------------------------------------------------+------------------------------------------------------+

Scalar Diffusion: Sphere of Scalar
------------------------------------------------
This tests scalar diffusion with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarDiffusionGaussian`_

.. _`Tests/test_files/ScalarDiffusionGaussian`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarDiffusionGaussian

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a5| image:: figures/tests/scalar_diff_start.png
        :width: 300

.. |b5| image:: figures/tests/scalar_diff_end.png
        :width: 300

.. _fig:scalar_diffusion_gaussian:

.. table:: Diffusion of a spherical blob of scalar

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a5|                         |                        |b5|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps (t = 0.01).       |
   +-----------------------------------------------------+------------------------------------------------------+

Scalar Diffusion: Sinusoidal Variation of Scalar
------------------------------------------------
This tests scalar diffusion with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarDiffusionSine`_

.. _`Tests/test_files/ScalarDiffusionSine`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarDiffusionSine

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a6| image:: figures/tests/scalar_diff_sine_start.png
        :width: 300

.. |b6| image:: figures/tests/scalar_diff_sine_end.png
        :width: 300

.. _fig:scalar_diffusion_sine:

.. table:: Diffusion of a scalar initialized as sin(x)

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a6|                         |                        |b6|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps (t = 0.2).        |
   +-----------------------------------------------------+------------------------------------------------------+


Scalar Advection/Diffusion by Uniform Flow With Different Spatial Orders
------------------------------------------------------------------------
This tests scalar advection and diffusion with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location (for 2nd order): `Tests/test_files/ScalarAdvDiff_order2`_

.. _`Tests/test_files/ScalarAdvDiff_order2`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarAdvDiff_order2

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a7| image:: figures/tests/scalar_advec_diff_start.png
        :width: 300

.. |b7| image:: figures/tests/scalar_advec_diff_end.png
        :width: 300

.. _fig:scalar_diffusion_uniform:

.. table:: Advection and diffusion of a spherical blob in a uniform velocity field (100,0,0)

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a7|                         |                        |b7|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps (t = 0.01).       |
   +-----------------------------------------------------+------------------------------------------------------+

Rayleigh Damping
----------------

This tests Rayleigh damping.  The problem is initialized as in the shear flow case, then
Rayleigh damping is applied with a target mean profile of (2,1,0).

Test Location: `Tests/test_files/RayleighDamping`_

.. _`Tests/test_files/RayleighDamping`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/RayleighDamping

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff


Isentropic Vortex: Stationary
-----------------------------
This tests advection of an isentropic vortex with triply periodic boundaries.

Test Location: `Tests/test_files/IsentropicVortexStationary`_

.. _`Tests/test_files/IsentropicVortexStationary`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IsentropicVortexStationary

Problem Location: `Exec/RegTests/IsentropicVortex`_

.. _`Exec/RegTests/IsentropicVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/IsentropicVortex

Isentropic Vortex: Advecting
----------------------------
This tests advection of an isentropic vortex with triply periodic boundaries.

Test Location: `Tests/test_files/IsentropicVortexAdvecting`_

.. _`Tests/test_files/IsentropicVortexAdvecting`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IsentropicVortexAdvecting

Problem Location: `Exec/RegTests/IsentropicVortex`_

.. _`Exec/RegTests/IsentropicVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/IsentropicVortex

Taylor Green Vortex: Advection
------------------------------------------------
This tests advection and diffusion with triply periodic boundaries.

Test Location: `Tests/test_files/TaylorGreenAdvecting`_

.. _`Tests/test_files/TaylorGreenAdvecting`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TaylorGreenAdvecting

Problem Location: `Exec/RegTests/TaylorGreenVortex`_

.. _`Exec/RegTests/TaylorGreenVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/TaylorGreenVortex

Taylor Green Vortex: Advection and Diffusion
------------------------------------------------
This tests advection and diffusion with triply periodic boundaries.

Test Location: `Tests/test_files/TaylorGreenAdvectingDiffusing`_

.. _`Tests/test_files/TaylorGreenAdvectingDiffusing`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TaylorGreenAdvectingDiffusing

Problem Location: `Exec/RegTests/TaylorGreenVortex`_

.. _`Exec/RegTests/TaylorGreenVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/TaylorGreenVortex

.. |a8| image:: figures/tests/TGV_start.png
        :width: 300

.. |b8| image:: figures/tests/TGV_end.png
        :width: 300

.. _fig:taylor_green_vortex:

.. table:: Scalar concentration

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a8|                         |                        |b8|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Flow field at t=0.                                |   Flow field at 10 steps (t = 1.6).                  |
   +-----------------------------------------------------+------------------------------------------------------+

Couette Flow (x-direction)
---------------------------

This tests Couette flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  At the high-z boundary
the velocity is specified to be :math:`U = (2,0,0)`.   The steady solution for this problem is
:math:`U = (z/8,0,0)` in the domain which is 16 units high in z.

Test Location: `Tests/test_files/CouetteFlow_x`_

.. _`Tests/test_files/CouetteFlow_x`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/CouetteFlow_x

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Couette Flow (y-direction)
---------------------------

This tests Couette flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  At the high-z boundary
the velocity is specified to be :math:`U = (0,2,0)`.   The steady solution for this problem is
:math:`U = (0,z/8,0)` in the domain which is 16 units high in z.

Test Location: `Tests/test_files/CouetteFlow_y`_

.. _`Tests/test_files/CouetteFlow_y`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/CouetteFlow_y

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Couette Flow with a coarse/fine boundary in z
---------------------------------------------

This is Couette flow started from rest, driven by the lid at the high-z boundary
(:math:`U = (2,0,0)`), with a static refined patch that covers only the lower half of the column
(:math:`0 \le z \le 8` of 16).  The diffusion front from the lid therefore crosses a coarse/fine
boundary in z.  The vertical implicit solve is used in all three RK stages
(``erf.vert_implicit_fac = 1``) with a fine-level diffusion number of about 6, and each fine column
is closed at the coarse/fine boundary with the coarse data at the stage time.  The test compares
the plotfile after 50 coarse steps against a gold file.

Test Location: `Tests/test_files/CouetteFlow_ImplicitCF`_

.. _`Tests/test_files/CouetteFlow_ImplicitCF`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/CouetteFlow_ImplicitCF

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Moisture diffusion with a coarse/fine boundary in z
---------------------------------------------------

The companion of the test above for the implicit moisture solve, which is done after the
acoustic substeps (``ERF_ImplicitPost.H``) rather than before them.  A moist layer
(:math:`q_v = 10` g/kg above :math:`z = 12` of 16, dry below) at rest diffuses down
(``erf.alpha_C = 4``) through a static refined patch over the lower half of the column,
with the vertical implicit solve in all three RK stages and two-way coupling.  Each fine
column is closed at the coarse/fine boundary with the coarse data at the stage time.  The
test compares the plotfile after 200 coarse steps against a gold file.

Test Location: `Tests/test_files/MoistDiffusion_ImplicitCF`_

.. _`Tests/test_files/MoistDiffusion_ImplicitCF`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/MoistDiffusion_ImplicitCF

Four levels made from scratch twice, with two-way coupling
----------------------------------------------------------

A uniform anelastic flow on four levels (``amr.ref_ratio_vect = 2 2 1`` on each), every refined
level stopping below the domain top, with two-way coupling.  With ``amr.iterate_grids`` (the
default) AMReX builds the levels one at a time and then regenerates them all from level 0 once the
finest level exists; levels 1 and 2 grow by the proper-nesting buffer in that pass and are made
from scratch a second time, while level 3 sits well inside level 2 and is not.  When level 2 is
made again it has to rebuild the flux register on its interface with level 3, which was built from
its first grids, and fill its own ghost cells, which the second tagging pass would otherwise fill
from a level 1 whose ghost cells are still empty
(`erf-model/ERF#4988 <https://github.com/erf-model/ERF/issues/4988>`_).  The test requires the run
log to show that second pass (level 2 made from scratch twice, level 3 once) and the uniform flow to
stay uniform on every level over three steps (``plt00000`` against ``plt00003``).  A register left
on the old grids stops the first step with an assertion in ``getAdvFluxReg``; without the ghost
fill the initial state is several m/s from uniform and the multigrid pressure solve fails in the
second step.

Test Location: `Tests/test_files/TwoWay_FourLevels_PartialDepth`_

.. _`Tests/test_files/TwoWay_FourLevels_PartialDepth`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TwoWay_FourLevels_PartialDepth

Problem Location: ``Exec/CanonicalTests/ABL``

Poiseuille Flow (x-direction)
-----------------------------

This tests Poiseuille flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  We initialize the solution with the steady parabolic
profile :math:`U = (1-z^2,0,0)` in the domain which runs from -1. to 1. in z.  The viscosity is
specified to be 0.1 and the imposed pressure gradient is :math:`Gp = (-0.2,0,0)`.

Test Location: `Tests/test_files/PoiseuilleFlow_x`_

.. _`Tests/test_files/PoiseuilleFlow_x`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/PoiseuilleFlow_x

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Poiseuille Flow (y-direction)
-----------------------------

This tests Poiseuille flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  We initialize the solution with the steady parabolic
profile :math:`U = (0,1-z^2,0)` in the domain which runs from -1. to 1. in z.  The viscosity is
specified to be 0.1 and the imposed pressure gradient is :math:`Gp = (0,-0.2,0)`.

Test Location: `Tests/test_files/PoiseuilleFlow_y`_

.. _`Tests/test_files/PoiseuilleFlow_y`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/PoiseuilleFlow_y

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Nonlinear Density Current
---------------------------
The density current problem tests the effects of gravity and the behavior at a slip wall.

See :ref:`sec:Verification` for more information.

Test Location: `Tests/test_files/DensityCurrent`_

.. _`Tests/test_files/DensityCurrent`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/DensityCurrent

Problem Location: ``Exec/CanonicalTests/DensityCurrent``

.. _`Exec/CanonicalTests/DensityCurrent`: https://github.com/erf-model/ERF/tree/development/Exec/CanonicalTests/DensityCurrent

Canonical RANS
---------------------------
Five cases exercise the one-equation :math:`k` RANS closure (see :ref:`RANS`)
on flat ground (neutral, stable and convective boundary layers) and on
terrain-fitted meshes (a 2D ridge and a 3D hill), each for 40 steps. Every
entry then runs the case's Python check script, which reads the plotfile
with a standard-library AMReX reader, averages or samples the fields, and
compares numbers against stated targets with tolerances: wall distance
against the exact distance to the terrain, length scale against its bounds,
the wall value of :math:`k` against :math:`u_*^2 / (c_\mu^0)^2`, dissipation
against AL01 Eq. 19, and, in the longer physics runs documented in each
case's README, the log law, GABLS1 depths and jets, the convective heat
budget and the hill-top speed-up. The script's exit code is the verdict; a
clean exit alone never passes a test. The ``_Poisson`` variants run the
terrain cases with the Poisson wall distance instead of the terrain height.

Test names: ``RANS_Neutral_ABL_Flat``, ``RANS_Stable_ABL_Flat``,
``RANS_Convective_ABL_Flat``, ``RANS_Neutral_Hill_2D`` (and ``_Poisson``),
``RANS_Flat_Fitted_2D`` (and ``_Poisson``), ``RANS_Neutral_Hill_3D`` (and
``_Poisson``); label ``rans``. ``RANS_WallDist_RaisedBase`` and
``RANS_WallDist_RaisedBase_StretchedZSplit`` run the neutral flat case for one
step with the bottom at 300 m, on a constant-dz mesh and on a stretched mesh
whose boxes are split in z, and check that the wall distance is the height
above the bottom wall. ``RANS_Neutral_Hill_2D_Realizability`` runs the
ridge twice, without and with the realizability cap of the closure
(``erf.rans_realizability``), and pins the capped viscosity and diffusivity
to their closed form cell by cell (``check_realizability.py``).
``RANS_Stable_ABL_Flat_LongTail`` runs the stable flat case from
``input_sounding_shear`` (a shear of 0.02 1/s above 100 m) twice, without
and with the long-tail stable mixing of the closure
(``erf.rans_long_tail_length = 30``), pins the viscosity and diffusivity to
:math:`\rho \max(c_\mu k^{1/2} l, K_m)` and
:math:`\rho \max(c_\mu' k^{1/2} l, K_h)` cell by cell with :math:`K_m` and
:math:`K_h` written out from the published form, compares the stored
:math:`N^2` and :math:`S` with the plotted profiles, and requires the mixing
to be active (``check_long_tail.py``).
``RANS_Neutral_ABL_Flat_LogShear`` runs the neutral flat case for one step from a
logarithmic wind profile with ``erf.rans_shear_stencil = central`` and with
``log_law``, and pins the shear of the closure to each stencil, to
:math:`u_*/(\kappa (z + z_0))` for ``log_law``, and the difference of the
production of k to the difference of the two shears (``check_log_shear.py``).
``RANS_Neutral_ABL_Flat_LogShear_Stretched`` repeats the pair on stretched
layers with boxes cut in the vertical, and
``RANS_Neutral_ABL_Flat_LogShear_Fitted`` on a terrain-fitted mesh over flat
ground, so that each mesh branch of the strain calculation is run.
The flat cases run with the MLMG projection
(``erf.use_fft=false``); the terrain-fitted cases need the FFT-preconditioned
projection and are registered only when the build enables FFT
(``ERF_ENABLE_FFT``).

``RANS_Checks_SelfTest`` tests the check scripts' own verdict logic rather
than any physics: it states, for each kind of comparison the shared
``rans_checks.py`` offers, what the check must decide for values inside and
just outside the stated tolerance or band, and fails when a check disagrees.
It also calls ``check_implicit_explicit_ke.py`` with malformed arguments (a
missing or non-numeric ``--tol``, too few plotfiles), each of which must print
the usage and exit with status 2 rather than fail with a traceback.
It runs no ERF executable; labels ``rans`` and ``unit``. It is registered
only when CMake finds a Python 3 interpreter, so a configuration without
one simply does not have the test rather than failing the unit stage.

Problem Location: `Exec/CanonicalTests/Canonical_RANS`_

.. _`Exec/CanonicalTests/Canonical_RANS`: https://github.com/erf-model/ERF/tree/development/Exec/CanonicalTests/Canonical_RANS

Restart parity
--------------
``MoistBubble_Kessler_Restart`` (MPI builds, not Windows) runs the moist bubble
deck with Kessler rain (``erf.moisture_model=Kessler``, the rain fields in the
plotfile) straight to step 8,
again to a checkpoint at step 4, and from that checkpoint to step 8, and
requires the two plotfiles at step 8 to be identical (``Tests/RunRestartParity.cmake``,
no gold file; label ``restart-parity``). Every run has a time limit of its own,
so a restart whose first step never finishes fails with a message. Until
September 2026 the restart path handed the microphysics its minimum cell
height only on terrain-fitted meshes; on a constant-dz mesh the sedimentation
substep count of the first restarted step was computed from an uninitialized
value and the step never finished. Only the schemes that size their
sedimentation substeps from that height are affected, namely Kessler
(``ERF_Kessler.cpp``) and SAM (``ERF_PrecipFall.cpp``, ``ERF_IceFall.cpp``);
Morrison, WSM6 and WDM6 store the minimum cell height but never read it.

Test Location: `Tests/test_files/MoistBubble_Kessler_Restart`_

.. _`Tests/test_files/MoistBubble_Kessler_Restart`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/MoistBubble_Kessler_Restart

``IBSEB_Cube_Restart``, ``IBSEB_RefinedLevels_Restart``,
``ImmersedTerrain_Hill_Restart`` and ``ImmersedTerrain_Hill_TwoLevel_Restart``
(MPI builds, not Windows) do the same for immersed forcing: the
``IBSEB_Cube`` deck through a checkpoint at step 17 to step 40, with the
velocities added to its plotfile; the two-level ``IBSEB_RefinedLevels`` deck
through step 7 to step 20; and the ``TerrainHill`` deck with
``erf.terrain_type = ImmersedForcing`` through step 7 to step 20, on one level
and on the deck's two. All but one compare with zero tolerance.
``IBSEB_RefinedLevels_Restart`` compares to 1e-8 relative: the restart leg
writes a plotfile at the restart step and the straight leg does not, and on two
levels writing a plotfile changes the solution at round-off (erf-model/ERF#4224;
5e-15 relative in theta without buildings, 1.7e-10 relative in w in this deck by
step 20); with plotfiles at the same steps in every leg that restart is
bit-exact too.

A restart rebuilds the immersed blanking (``terrain_IB_mask``) rather than
reading it from the checkpoint, and ``erf.ibseb`` builds its faces from it.
Until October 2026 the restart path built it without clearing the almost-fluid
cells (solid fraction below ``eb2.small_volfrac``) as a fresh start does, so the
restarted run applied the wall law in cells the straight run leaves alone: 0.2
m/s in u on one level and 0.85 m/s on the refined level of the hill, and 6e-5
m/s in u and 8e-6 K in the face skin temperatures of the cube (the faces
themselves were the same; they take the cells with a blanking of at least 0.5).
A fresh start, a regrid and a restart now build the blanking with the same
function, ``ERF::make_terrain_blanking``.

Test Location: `Tests/test_files/IBSEB_Cube`_, `Tests/test_files/IBSEB_RefinedLevels`_,
`Tests/test_files/TerrainHill`_

.. _`Tests/test_files/IBSEB_Cube`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IBSEB_Cube

.. _`Tests/test_files/IBSEB_RefinedLevels`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IBSEB_RefinedLevels

.. _`Tests/test_files/TerrainHill`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TerrainHill

Closure box, rank and tiling parity
-----------------------------------
The ``Closure_BoxParity_*`` tests (MPI builds, not Windows; label ``box-parity``)
run the unstable, perturbed ABL deck of ``ABL_MRF_Tiling`` twice: on one box, on
one rank, without tiling, and on four 16 x 16 x 32 boxes on two ranks with 8 x 8
tiles. The plotfiles after 10 steps must agree to a relative tolerance of 1e-9
(``Tests/RunBoxParity.cmake``, no gold file). The entries choose the physics on
the command line: the Deardorff closure, once with ``erf.vert_implicit = false``
and once with the implicit vertical solve that ERF uses by default; the k-eqn
closure with its PBL-height length cap; the MYNN25, MYNNEDMF, MYJ and native
SHOC PBL schemes; MYNNEDMF again with ``erf.mynnedmf.coupling = tendency``
(``MYNNEDMF_Tendency``), in which the scheme's column solve, mass-flux transport
included, updates the state itself, and with ``erf.most.pblh_calc = MYNNEDMF`` and
``erf.most.include_wstar = true``, so that the scheme's PBL height reaches the
surface fluxes; Kessler microphysics on a moist sounding; and Smagorinsky on a
stretched mesh whose levels are chosen so that they sum to the top of the domain.
With the FFT build, two more run the anelastic MidPoint integrator with the
Deardorff closure and with Kessler microphysics.
Until September 2026 the anelastic integrator copied the projected momentum
into the fluxes of the slow scalars tile by tile inside the loop that advects
them, so the turbulent kinetic energy, moisture and passive scalars of anelastic
runs depended on the tile size. The boxes are never split in z, so the column
solves apply. The moist sounding is supersaturated below 150 m so that Kessler
condenses, autoconverts and sediments within the ten steps of the run; otherwise
``qc`` and ``qp`` would be compared as zero against zero. MYNNEDMF computed its
diffusivities on a box grown by one cell in the vertical, so its vertical-derivative
stencil reached two cells outside the domain; it now uses the valid box, as MYNN25
does. The ghost values it computed were discarded in any case, since
``ComputeTurbulentViscosity`` refills every eddy-viscosity ghost cell after the
scheme returns, and dropping them leaves the answer bit for bit unchanged.

Test Location: `Tests/test_files/Closure_BoxParity`_

.. _`Tests/test_files/Closure_BoxParity`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/Closure_BoxParity

Conservation across coarse/fine boundaries
------------------------------------------
The ``Conservation_*`` tests (label ``conservation``, no gold file) run a closed domain and
require an integral that ERF prints every step with ``erf.sum_interval = 1`` to be the same at the
start and the end of the run (``Tests/RunConservation.cmake``; see ``erf.sum_interval`` in
:ref:`Inputs <examples-of-usage-9>`). Most run a two-level deck with two-way coupling, slip walls
in z and periodic in x and y, and check the composite integral of a scalar (``RHO SCALAR SL/ML``
or ``RHO QTOTAL SL/ML``); the ``Conservation_TerrainSlipWall_*`` and
``Conservation_SlipWall*_Flat`` tests below run one level and check ``MASS``. The integral weights
each cell by :math:`\det J/(m_x m_y)` and masks the covered cells, so it is the quantity the
discretization conserves on any mesh and with any refinement ratio. The two values must agree to
12 significant digits in double precision and to 5 in single precision (the
``Conservation_TerrainSlipWall_*`` and ``Conservation_SlipWall*_Flat`` tests are registered in
double precision only).

That holds only if the reflux at the coarse/fine faces includes the diffusive fluxes, both the
explicit ones and the implicit part of the vertical ones (erf-model/ERF#4323). Before that fix
every one of these tests failed: the moisture integral changed by about 1e-3 relative, and the
scalar integral by 1e-4 to 3e-4 (2e-8 with Smagorinsky diffusion alone).

The four ``Conservation_MoistDiffusion_*`` tests run 100 steps of the ``MoistDiffusion_ImplicitCF``
deck, whose patch has a coarse/fine face normal to z, and check the total moisture.
``Implicit``, ``ImplicitStretched`` and ``ImplicitTerrain`` diffuse it with the implicit vertical
solve in every RK stage, on a flat mesh, a stretched mesh (``erf.initial_dz = 0.4``) and a
terrain-fitted one (``erf.terrain_type = StaticFittedMesh``). ``Explicit`` diffuses it
explicitly (``erf.vert_implicit = false``, ``erf.alpha_C = 0.4``).

The ``Conservation_ScalarDiffusion_*`` and ``Conservation_ScalarAdvection_*`` tests run the
``ScalarDiffusion_Reflux`` deck: a scalar blob diffusing for 50 steps through a patch over the
middle half of the domain in x and y and the lower half in z, so through faces normal to all
three directions. ``Flat`` runs it as it stands. ``Terrain`` uses a terrain-fitted mesh over flat
terrain and ``Hill`` one over a hill (a radial Witch of Agnesi, 0.25 high, half-width 0.15),
``Stretched`` a stretched mesh (``erf.initial_dz = 0.025``), ``MapFactor`` map factors
(``erf.test_mapfactor = true``), and ``Ratio221`` 2 x 2 x 1 refinement. ``Anelastic`` uses the
anelastic MidPoint integrator, which refluxes its second RK stage rather than the third.
``AnelasticRK2`` uses the anelastic RK2 integrator, whose update averages its two stages, so it
refluxes half the fluxes of each; ``Conservation_ScalarAdvection_AnelasticRK2`` runs it with the
scalar advected (``prob.U_0 = 10``, ``prob.V_0 = 5``) and not diffused. Until erf-model/ERF#4331
was fixed the RK2 integrator refluxed its second stage alone, at full weight, and both RK2 tests
failed: the scalar integral changed by 2.6e-6 relative with diffusion and 1.4e-5 with advection.
``Smagorinsky`` advects the scalar with a sheared wind and diffuses it with Smagorinsky diffusion
alone.

Until erf-model/ERF#4330 was fixed the hill test failed even on one level: the scalar diffused
through the bottom wall where the terrain slopes (5.9e-5 relative in this run).

A Deardorff or k-equation TKE always dissipates, so the implicit diffusion of TKE is not tested
here. It goes through the same functions as that of moisture.

EB runs do not reflux diffusive fluxes, and ERF warns when two-way coupling is used with EB and
diffusion.

The ``Conservation_TerrainSlipWall_*`` tests run the ``TerrainSlipWall_Mass`` deck on one level:
a closed, fully compressible 1 km x 1 km x 500 m box (slip walls on all six faces) over terrain
that slopes into its walls, where a 10 K warm bubble sets up a flow for 40 steps, and require
the domain mass not to change. ``RidgeX`` has a ridge in x (a Witch of Agnesi 100 m high with a
half-width of 150 m, still about 8 m high and sloping at the x walls), ``RidgeY`` the same ridge
in y, and ``Hill`` a radial hill. Over terrain that slopes normal to a wall, the terrain term of
the horizontal pressure gradient is not zero on the wall face; until the acoustic substeps kept
the normal momentum on wall faces at its stage value (zero on a slip wall), they carried mass
through the walls (3e-11 to 1e-10 relative in these runs), which the boundary fill only hid by
resetting the momentum after each substep.

``Conservation_SlipWallTheta_Flat`` and ``Conservation_SlipWallRayleigh_Flat`` run the same deck
without terrain. The first gives ``theta = 290`` on the four side walls, against about 300 K
inside: the ghost cells of (rho theta) are then not an even reflection, so the pressure gradient
on the wall faces is not zero even on a flat mesh. The second damps u and v toward the 5 / 3 m/s
wind of ``input_sounding_wind`` with fast Rayleigh damping, which is not zero on a wall face
where u = 0. Until the substep without terrain also kept the wall faces at their stage value,
the mass changed by 2.7e-8 and 4.1e-6 relative in these runs.

Test Location: `Tests/test_files/MoistDiffusion_ImplicitCF`_,
`Tests/test_files/ScalarDiffusion_Reflux`_, `Tests/test_files/TerrainSlipWall_Mass`_

.. _`Tests/test_files/ScalarDiffusion_Reflux`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarDiffusion_Reflux

.. _`Tests/test_files/TerrainSlipWall_Mass`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TerrainSlipWall_Mass

Mass Source
-----------
The ``MassSource_*`` tests (with Python, not Windows) check the localized mass source
(:ref:`sec:MassSourceInputs`). The ``MassSource`` deck injects a constant 1.0e4 kg/s, with the
tracer on, from the cells within 100 m of the center of a closed 1 km x 1 km x 500 m box (slip
walls on all six faces) and less than 100 m above the ground, for 20 fully compressible steps.
Nothing enters or leaves, so ``Tests/check_mass_source.py`` requires the domain mass ERF prints
to grow by the mass injected and the tracer integral, zero at the start, to equal it, both to
1e-9 relative in double precision; where a theta is given it also requires the
:math:`\rho\theta` integral to grow by theta times the mass injected.

- ``Flat`` runs the deck as it stands (and checks :math:`\rho\theta` with the uniform 300 K).
- ``Hill`` runs over a cos\ :sup:`4` hill 100 m high and 800 m across on the terrain-fitted mesh
  (so the source volume includes the terrain metric; the hill is flat where it meets the walls).
- ``Stretched`` runs on a stretched mesh (``erf.initial_dz = 10``, ratio 1.1).
- ``SplitZ`` splits the grids in z (without acoustic substepping), so some boxes do not reach
  the ground.
- ``RateTable`` reads a table that ramps to 1.0e4 kg/s over 5 s and holds it to 8 s (55000 kg),
  which only a source evaluated at the right stage times integrates exactly.
- ``Theta`` injects at ``erf.mass_source.theta = 280``, and ``NoTracer`` with the tracer off,
  where the scalar integral must stay zero.
- ``AMR``, ``AMR_Away``, ``AMR_Aloft`` and ``AMR_Cut`` refine a patch, coupled two-way, that
  holds the whole source region, none of it, the column above it but not the region, and half
  of it; the composite mass must grow by the mass injected in each.

``MassSource_Anelastic_Abort`` requires ERF to stop at start-up when the deck is run anelastic.

Test Location: `Tests/test_files/MassSource`_

.. _`Tests/test_files/MassSource`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/MassSource

Terrain Poisson operator at Neumann faces
-----------------------------------------
The ``TerrainPoisson_*`` tests (MPI builds, not Windows) check the anelastic projection on a
terrain-fitted mesh where the terrain slopes at a Neumann face of the region being solved
(:ref:`subsec:TerrainNeumannFaces`). The deck is a 100 m hill on 32 x 32 x 16 cells with one
refined level (ratio 2 2 1) whose four coarse/fine faces lie on the hill's flanks; run on one
level inside slip walls, the hill's slopes reach the walls instead. ERF prints the divergence
before and after every solve (``erf.mg_v = 1``), and ``Tests/check_terrain_poisson_divergence.py``
requires each solve on the checked level to leave no more than the constant that a singular
solve cannot remove, within the solver tolerance. ``TerrainPoisson_TwoLevelHill`` checks the refined level and
``TerrainPoisson_SlopingWalls`` the walled level: each leaves at most 1e-9, where the operator
before erf-model/ERF#4279 (no zero-flux faces; development at 905623352) left up to 1.6e-2 and
7.6e-4.
``TerrainPoisson_TwoPatches`` refines two separate patches on the flanks, so that level 1 is
solved as two regions (development stopped there with a segmentation fault).
``TerrainPoisson_MapFactors`` and ``TerrainPoisson_MapFactors_Walls`` run the two decks with
``erf.test_mapfactor`` (map factors 0.5 and 0.25), where the projection used to leave 75 % of
the divergence after every solve.
``TerrainPoisson_Hill_BoxParity`` (one box on one rank against split boxes) and
``TerrainPoisson_Hill_Restart`` check the decomposition and a restart;
``TerrainPoisson_DivergenceChecker_SelfTest`` feeds the checker made-up logs on both sides of
its limit. These runs need the FFT build; the self-test does not.

The same checks run with ``erf.terrain_poisson_solver = mlmg`` and ``gmres_mlmg``
(:ref:`subsec:TerrainMLMG`), which need no FFT and so run in every MPI build:
``TerrainPoisson_TwoLevelHill_{mlmg,gmres_mlmg}``, ``TerrainPoisson_SlopingWalls_{mlmg,gmres_mlmg}``,
``TerrainPoisson_TwoPatches_mlmg``, ``TerrainPoisson_MapFactors_mlmg``,
``TerrainPoisson_OutflowFace_{mlmg,gmres_mlmg}`` (an Outflow face, so a non-singular solve),
``TerrainPoisson_OneCellStrip_{mlmg,gmres_mlmg}`` (one cell wide between a wall and an Outflow
face over sloping terrain) and ``TerrainPoisson_PeriodicApart_mlmg`` (two patches at the two
ends of a periodic direction that do not face each other) (at a solver
tolerance of 1e-10, leaving at most 1.2e-11 on the checked level);
``TerrainPoisson_Hill_BoxParity_MLMG`` and ``TerrainPoisson_Hill_Restart_MLMG``; and three start-up
or first-solve aborts (an unknown solver, a refined region that is not a rectangle, refined
patches meeting across a periodic boundary), and in double precision
``TerrainPoisson_Abort_MLMGNotConverged`` (MLMG stops with a message naming the inputs to
change). In FFT builds ``TerrainPoisson_Hill_SolverAgreement``,
``TerrainPoisson_SlopingWalls_SolverAgreement`` and ``TerrainPoisson_OutflowFace_SolverAgreement``
compare FFT-GMRES on one box with MLMG on split boxes, to 1e-8. ``TerrainPoisson_StretchedWalls_SolverAgreement``
and ``TerrainPoisson_PartialDepthStretched_SolverAgreement`` make the same comparison on a mesh
stretched in z (first layer 20 m, ratio 1.1), the first inside slip walls and the second with a
refined level that covers k = 4 to 11 of 16 layers, so that the slope term at the bottom and at the
top of a region is taken with the same spacing by both operators
(:ref:`subsec:TerrainStretchedTopSide`).

Test Location: `Tests/test_files/TerrainPoisson_Hill`_

.. _`Tests/test_files/TerrainPoisson_Hill`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TerrainPoisson_Hill

Station time series
-------------------
``StationSampling_BoxParity`` and ``StationSampling_Restart`` cover the station
time series written by ``erf.station_names`` (see :ref:`sec:Inputs`). A station
value is an interpolation from whichever level and whichever box happens to
cover the point, so the two things most likely to break it are a change of
decomposition and a restart, and both are checked against the run that does it
in one piece. Beyond the plotfile comparison every parity test makes, each
compares ``Output_Stations/Center.dat`` line by line, to the ten significant
digits the series prints rather than the six a data log prints
(``DATALOG_SIGDIGITS`` in ``Tests/RunBoxParity.cmake`` and
``Tests/RunRestartParity.cmake``). ``Center.dat`` is the series compared because
it is the one that varies; the stations in the still air away from the bubble
would compare a constant against a constant. The restart comparison strips the
comment lines first, since the restarted run marks the seam with a comment the
straight run does not have.

The deck is the Straka density current refined over the lower middle of the
domain, with four stations chosen so that the run touches every path the sampler
has: ``Center``, two locations inside the refined region with two heights each,
so the values come from level 1 and the vertical interpolation runs; ``Edge``,
inside the outer half cell of the non-periodic ``x`` boundary, where the
horizontal stencil collapses onto the edge cell; ``Wrap``, inside the outer half
cell of the periodic ``y`` boundary, where the stencil reaches across the
periodic image; and ``Surface``, a 2D diagnostic, which has no height and is
filled by the 2D plotfile path rather than the 3D one. The refined box stops
halfway up the domain, so the deck also pins down the level test: a level
supplies a station when it covers the column from the bottom of the domain up
through the cells the vertical interpolation reads, not when it covers the whole
column, and with ``erf.v = 1`` the sampler prints the level it chose for each
station. The deck lowers ``erf.station_buffer_steps`` to 2, well below its
default of 100, so that a ten-step run exercises the flush path and, on the
restart, the header check that fires with the first flush of the restarted run.

``SamplerStartTime`` runs the same deck, with a vertical line and a horizontal
plane added, without and with ``erf.line_sampling_start_time``,
``erf.plane_sampling_start_time`` and ``erf.station_sampling_start_time``
(``Tests/RunSamplerStartTime.cmake``). With them a sampler must write nothing
before its start time, the station row at the initial condition included, and
from then on what the run without them writes at the same steps: the line and
plane plotfiles are compared at zero tolerance and the station rows as text, and
so is the final plotfile, since a start time must not change the answer. The
line is written every 2 steps and starts at a time it is written at; the plane is
written at an interval in time and starts between two of its times, so that the
test also pins that a start time does not shift the samples after it. Both tests
set a time step of 0.125 s, so that the times are exact. ``StationSampling_StartTime_Restart``
restarts from a checkpoint written before the stations' start time, when no
station file exists yet, and requires the series of the run in one piece.

Test Location: `Tests/test_files/StationSampling`_

.. _`Tests/test_files/StationSampling`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/StationSampling

Combined scalar fluxes change the answer by roundoff only
---------------------------------------------------------
The ``CombinedFluxes_*`` tests (label ``option-parity``, no gold file) run a deck
with ``erf.combine_scalar_fluxes`` off and on and require the scalars to agree to a
relative tolerance of 1e-9 but not to be identical, since identical plotfiles would
mean that the combined path did not run. They cover a moist bubble on two levels
coupled two-way (compressible, anelastic and pseudo-incompressible), open lateral
boundaries with map factors that vary in x and y, and turbulent kinetic energy with
Deardorff above a surface layer. They are registered in double precision only.

Station output does not change the answer
-----------------------------------------
The two ``StationSampling_AnswerParity*`` tests (label ``option-parity``) hold
the sampler to the claim made in :ref:`sec:Inputs`, that turning station output
on does not change the solution. Each runs one deck twice, once with the
stations off and once with them on, and requires the plotfile to be identical
**bit for bit** -- ``--rel_tol 0 --abs_tol 0``, not the tolerances the gold-file
tests use, because a diagnostic that moves the answer at all is a bug rather
than a tolerance question (``Tests/RunOptionParity.cmake``, no gold file). Both
legs run on the same number of ranks with the same decomposition, so anything
that survives is the sampler's own doing. Each names a file the "on" leg must
write and the "off" leg must not, so a misspelled option cannot pass as
agreement, and the harness refuses two legs given the same options.

The claim is not free, which is why it is tested. The sampler asks
``BuildPlot3DScratch`` not to average the microphysics state down
(``sync_solution = false``), since that call modifies the coarse solution. What
it still does at every sampled step is fillpatch the state on every level up to
the highest one a station is on, re-point the ``qmoist`` pointers on every
level, and fill the requested variables over whole levels. Two decks cover the
paths that could break:

* ``StationSampling_AnswerParity`` on the ``StationSampling`` deck -- two
  levels, dry. The one of the two whose station resolves to level 1, so it is
  the case that exercises ``FillPatchFineLevel``.
* ``StationSampling_AnswerParity_MOST`` on ``ABL_MOST`` -- the surface layer.
  ``u_star`` and ``t_star`` are 2D diagnostics of the MOST path, so the "on" leg
  reads what the surface layer computed as well as the 3D state.

Two gaps are left open. The first is the configuration the
``sync_solution = false`` argument exists for: Lagrangian microphysics on two
levels with ``CouplingType::TwoWay``, where ``BuildPlot3DScratch`` would
otherwise average the microphysics state down onto the coarse solution. No
answer-parity test runs it, so that argument is held by reading rather than by
measurement.

The second is a run driven by time-dependent lateral boundary data, the
remaining case where an extra fill at ``t_new`` could in principle matter.
There is no ``nc_bdy_file`` fixture under ``Tests/test_files``, and the decks
that read one
(``Exec/RegTests/WPS_Test``, ``Exec/RegTests/MetGrid``, the Katrina inputs under
``Exec/CanonicalTests/Hurricanes``) need NetCDF input that CI does not have. The
argument that it is safe is that the boundary path reaches
``ReadBndryPlanes::interp_in_time``, which memoizes on the requested time and is
otherwise a pure function of it, so a second fill at ``t_new`` re-derives what
the step already wrote rather than consuming a read. That is an argument, not a
measurement.

Ekman Spiral
---------------------------
The Ekman spiral problem tests the computation of the stress term internally and at no-slip walls, as well as Coriolis and geostrophic forcing.

See :ref:`sec:Verification` for more information.

Test Location: `Tests/test_files/EkmanSpiral`_

.. _`Tests/test_files/EkmanSpiral`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/EkmanSpiral

Problem Location: `Exec/CanonicalTests/EkmanSpiral`_

.. _`Exec/CanonicalTests/EkmanSpiral`: https://github.com/erf-model/ERF/tree/development/Exec/CanonicalTests/EkmanSpiral

.. _sec:TilingInvariance:

Tiling and threading invariance
-------------------------------
A loop that iterates correctly over ``MFIter`` tiles does the same arithmetic on
every cell as the untiled loop, only visiting the cells in a different order. So
changing the tile size or the number of OpenMP threads must not change the
answer, not even in the last bit. The tests labeled ``tiling`` check this. They
are not part of the ``regression`` label, because each runs its deck six to ten
times and is meant for an OpenMP build:

.. code-block:: bash

   cmake -DERF_ENABLE_OPENMP=ON -DERF_ENABLE_MPI=ON ...
   ctest -L tiling

A label selects tests but does not exclude them, so a plain ``ctest`` runs this
suite too. Use ``ctest -LE tiling`` to leave it out.

Each test (``Tests/RunTilingInvariance.cmake``, registered in
``Tests/TilingInvariance.cmake``) runs one deck

#. untiled on one thread, which is the reference;
#. on one thread with each of several tile sizes (by default ``1024000 8 8``,
   ``8 8 1024000`` and ``4 4 4``), which catches a loop that reads or writes
   outside its tile, or that reads what another tile has already written;
#. twice on ``ERF_TILING_THREADS`` threads (4 by default) with the last tile
   size, which catches races between threads;

and requires every plotfile to equal the reference with ``fcompare`` at zero
tolerance. Agreement between two runs proves nothing if neither is really tiled
or if the fields compared are constant. So a test also fails if a tile size
splits no level-0 box in a direction it limits, or if a field listed in its
``VARYING`` argument is uniform in the reference.

To show that a change meant to enable tiling or threading changes no answers,
set ``ERF_TILING_REFERENCE_EXE`` to an ``erf_exec`` built from the code before
the change:

.. code-block:: bash

   ERF_TILING_REFERENCE_EXE=/path/to/old/erf_exec ctest -L tiling

Each test then also runs the deck untiled with that executable, and the result
must be identical.

Some decks cannot be tile-size invariant. That's not because of an ERF loop but
because AMReX's sums and dot products (``FabArray::sum``, ``Dot``) add up one
tile at a time, so their rounding follows the tile size. MLMG and its BiCGStab
bottom solver use these sums, and BiCGStab can turn a difference in the last bit
of a dot product into a difference as large as its stopping tolerance, by
stopping after a different number of iterations. Decks registered with
``TILE_DEPENDENT_SUMS`` (currently the pseudo-incompressible and four-level
anelastic decks) are therefore compared only at equal tile sizes. Every run sets
``amrex.regtest_reduction=1``, so those sums depend on the tile size and not on
the thread count. The threaded runs must equal the one-thread run with the same
tile size. With ``ERF_TILING_REFERENCE_EXE`` set, the old executable is run with
every tile size as well, and each run must equal the new one with the same tile
size.

Most decks under ``Exec`` set ``fabarray.mfiter_tile_size = 1024 1024 1024``,
which turns tiling off. The tests override it on the command line.

This suite is separate from the tiling parity tests registered with
``add_test_tiling_parity`` (``Tests/RunTilingParity.cmake``), such as
``ABL_MRF_Tiling`` and ``ABL_MYNN25_Tiling``. Those are part of the ``regression``
label and run in CI. Each compares one run at the default CPU tile size with an
untiled one, within the regression tolerance, without setting the thread count.
They compare the 2D plotfile as well, so they cover 2D fields such as ``pblh`` and
``u_star``. This suite does not write a 2D plotfile.
