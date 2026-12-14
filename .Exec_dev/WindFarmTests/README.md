# Generalized actuator disk for wind farms

This test case simulates the flow through the
[AWAKEN King Plains wind farm](https://awaken-benchmark.readthedocs.io/en/latest/field_site.html)
([wind farm location](https://eerscmap.usgs.gov/uswtdb/viewer/#10.22/36.346/-97.4708)),
with each of its 88 wind turbines represented by the generalized actuator disk (GAD) model.

## About the model

The generalized actuator disk model (see the Appendix of
[Mirocha et al. 2014](https://doi.org/10.1063/1.4861061) and Chapter 3 of
[Small Wind Turbines](https://doi.org/10.1007/978-1-84996-175-2)) models the wind turbine
as a disk, similar to the simplified actuator disk model, but takes into account the details of the
[blade geometry](https://github.com/NREL/openfast-turbine-models/blob/main/IEA-scaled/NREL-2.8-127/20_monolithic_opt2/OpenFAST/NREL-2p8-127_AeroDyn15_blade.dat)
and the
[sectional coefficients of the blade airfoil cross-sections](https://github.com/NREL/openfast-turbine-models/tree/main/IEA-scaled/NREL-2.8-127/20_monolithic_opt2/OpenFAST/Airfoils).
The rotation of the blades is taken into consideration as well.

## How to run

1. Build the executable in `ERF/.Exec_dev/WindFarmTests`:

   ```
   cd ERF/.Exec_dev/WindFarmTests
   make -j8
   ```

2. Run the AWAKEN King Plains case from the folder that holds its inputs
   (the turbine location, specification, blade and airfoil tables are read
   from the run directory):

   ```
   cd WindFarm/GeneralActuatorDisk
   mpirun -n 4 ../../<exec> inputs_AWAKEN_GeneralAD_KingPlains
   ```

   where `<exec>` is the executable built in step 1 (`ERF3d.*.ex`).

## What to expect

The inputs set a uniform flow of about 10 m/s at 45 degrees to the x-axis
(`prob.U_0 = prob.V_0 = 7.07`) over an 18 km x 10 km x 1 km domain.

- Wakes form behind each of the turbines and are advected along the flow direction.
  The figure below shows the hub-height velocity contours at t = 20 min.
- The total power output of the wind farm (in kW) is written at every time step to
  `power_output_GeneralAD.txt`.
- `turbine_locations.vtk`, `actuator_disks_all.vtk`, `actuator_disks_in_dom.vtk` and
  `averaging_disks_in_dom.vtk` are written at the start of the run, and can be used to
  visualize the turbine locations, the actuator disks and the upstream velocity sampling disks.

<img width="667" alt="GAD_KingPlains" src="https://github.com/user-attachments/assets/f8635b40-4c6d-455c-af74-b1d78800c42b">

## Details

See the [docs](https://erf.readthedocs.io/en/latest/theory/WindFarmModels.html#generalized-actuator-disk-model)
for the details of the implementation.
