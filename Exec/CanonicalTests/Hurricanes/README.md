# Running Hurricane Simulations

This folder contains input files for hurricane simulations on the standard executable,
`erf_exec`, started and forced either from WRF files (`wrfinput`, `wrfbdy` and `wrflow`) or
from ERA5 data processed by erftools.  The plotting scripts for the storm track and intensity
are in `PythonScripts`.

## Running a Hurricane Simulation

1. Download the required WRF files for the hurricane from the corresponding links below.
2. Compile ERF by running:
   ```
   make -j8
   ```
   in the `Exec` directory.
3. Run ERF using the corresponding `inputs` file for hurricane from the `InputFiles` directory.


## WRF files

### Katrina
```
wget "https://zenodo.org/records/21083216/files/WRFFiles_HurricaneKatrina2005.zip?download=1" -O WRFFiles_HurricaneKatrina2005.zip
```

## Example

For **Hurricane Katrina**:

1. Download the WRF files
2. Use one of the `inputs` files in the `InputFiles/Katrina` directory to run ERF.

## Running from ERA5 data

`InputFiles/Katrina/inputs_Katrina_ERA5_CustomBinary` starts Katrina from ERA5 data
(`erf.init_type = CustomBinary`), relaxes the lateral boundaries towards it, and takes the
sea-surface temperature and the land-sea mask of the surface layer from it.

The easiest way to get the data is to ask an AI coding agent with erftools' agent skill,
[erf-reanalysis-data](https://github.com/erf-model/erftools/tree/main/skills/erf-reanalysis-data)
(see "Setting up a real-data run with an agent skill" in ERF's documentation), for example "Set
up an ERF run of Hurricane Katrina from ERA5, starting 2005-08-27 00 UTC, with 3-hourly forcing
for 4 days".  By hand, the steps are:

1. Generate the files with erftools, following the README of
   [notebooks/era5](https://github.com/erf-model/erftools/tree/main/notebooks/era5)
   (or [notebooks/gfs](https://github.com/erf-model/erftools/tree/main/notebooks/gfs) for GFS
   data).  The script writes the 3-D files to `Output/ERA5Data_3D`, the surface files to
   `Output/ERA5Data_Surface`, and the domain extents to `Output/domain_extents.txt`.
2. Copy `Output/ERA5Data_3D` and `Output/ERA5Data_Surface` to the run directory, as
   `ERA5Data_3D_Katrina` and `ERA5Data_Surface_Katrina` (or change
   `erf.custom_binary.boundary_data_dir` and `erf.custom_binary.surface_data_dir`).  ERF takes
   the files of each folder in alphabetical order, one every
   `erf.custom_binary.data_interval_in_hrs`, so the folders must hold no other `.bin` files.
3. Copy the first file of the 3-D folder to the run directory as the initial state, named by
   `erf.custom_binary.init_file`.  It may also come from another source (ERA5 for the initial
   state and GFS for the forcing, for example), but it must be for the same time and area as the
   first boundary file.
4. Set `geometry.prob_lo` and `geometry.prob_hi` to the extents in `Output/domain_extents.txt`.
5. Run `erf_exec` with the inputs file.

This replaces the separate hurricane executable that used to live in `.Exec_dev/Hurricane`.
