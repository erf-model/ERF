# Generalized actuator disk for wind farms

This test case simulates the flow through the
[AWAKEN King Plains wind farm](https://awaken-benchmark.readthedocs.io/en/latest/field_site.html)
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

The initial condition is a uniform flow of about 10 m/s at 45 degrees to the x-axis
(`prob.U_0 = 7.07`, `prob.V_0 = 7.07`, `prob.W_0 = 0.0`), with the actuator disks
facing the flow (`erf.turb_disk_angle_from_x = 135.0`).

The run writes the following outputs:

- `actuator_disks_all.vtk`, `actuator_disks_in_dom.vtk` and `averaging_disks_in_dom.vtk`:
  VTK files for the actuator disks and the upstream velocity sampling disks.
- `power_output_GeneralAD.txt`: the total power output of the wind farm (in kW) vs time.

Figures below shows the velocity magnitude for all the wind turbines at the hub height of 89 m (left), and a zoomed-in view of the same (right) showing the actuator disks, and the power output for the windfarm as a function of time.

<p>
  <img width="500" alt="Velocity magnitude at the hub height for all the wind turbines" src="https://github.com/user-attachments/assets/40ee81c7-62c9-4df7-9f3e-f94f8b0a75c4">
  <img width="430" alt="Zoomed-in view of the velocity magnitude at the hub height" src="https://github.com/user-attachments/assets/af3b9255-c9ba-4027-a827-8428599ff993">
</p>

<img width="500" alt="Power output of the entire wind farm as a function of time" src="https://github.com/user-attachments/assets/0bfcc733-e13e-4548-97c3-38f3875b4bd4">

## Details

See the [docs](https://erf.readthedocs.io/en/latest/theory/WindFarmModels.html#generalized-actuator-disk-model)
for the details of the implementation.
