# ERF-native MYNN-EDMF

This directory holds the ERF-native implementation of the Mellor–Yamada–Nakanishi–Niino
(MYNN) boundary-layer scheme with the eddy-diffusivity/mass-flux (EDMF) extension, as
selected with `erf.pbl_type = MYNNEDMF`.

## Provenance

The column physics is a port of WRF v4.6.1 `phys/module_bl_mynn.F` (identical to
v4.6.0), the version the earlier partial C++ translation in ERF followed.  From WRF v4.7
the scheme lives in the separate MYNN-EDMF repository; that version is not the reference.

References:

```text
Nakanishi, M., and H. Niino, 2009: Development of an improved turbulence closure model
for the atmospheric boundary layer. J. Meteor. Soc. Japan, 87, 895-912.

Olson, J. B., J. S. Kenyon, W. M. Angevine, J. M. Brown, M. Pagowski, and K. Suselj,
2019: A description of the MYNN-EDMF scheme and the coupling to other components in
WRF-ARW. NOAA Technical Memorandum OAR GSD-61. https://doi.org/10.25923/n9wm-be49
```

Every routine was checked against the Fortran compiled in double precision, on generated
columns over the supported options; the whole column driver matches WRF's
`mynn_bl_driver` to 1e-11 relative or better over several steps.  The gtest fixtures in
`Tests/Unit/MYNNEDMF` keep that comparison in CI, and `Tests/Unit/MYNNEDMF/wrf_reference`
has the harness that made them.

## Layout

| File | WRF routines |
|---|---|
| `ERF_MYNNEDMFColumn.H` | column views, work-column stack, constants, options |
| `ERF_MYNNEDMFUtils.H` | `esat_blend`, `qsat_blend`, `xl_blend`, `phim`, `phih`, `condensation_edmf`, `SCALE_AWARE`, `tridiag2` |
| `ERF_MYNNEDMFLevel2.H` | `GET_PBLH`, `mym_level2` |
| `ERF_MYNNEDMFLength.H` | `boulac_length`, `mym_length` |
| `ERF_MYNNEDMFInitialize.H` | `mym_initialize` |
| `ERF_MYNNEDMFTurbulence.H` | `mym_turbulence` |
| `ERF_MYNNEDMFPredict.H` | `mym_predict` |
| `ERF_MYNNEDMFCondensation.H` | `mym_condensation` |
| `ERF_MYNNEDMFMassFlux.H` | `DMP_mf` |
| `ERF_MYNNEDMFTendencies.H` | `mynn_tendencies`, `moisture_check` |
| `ERF_MYNNEDMFDriver.H` | one column of `mynn_bl_driver` (`mynn_column_init`, `mynn_column_step`) |
| `ERF_MYNNEDMFState.H` | per-level state, diagnostics and `erf.mynnedmf.*` options |
| `ERF_MYNNEDMFCoupling.cpp` | `ComputeDiffusivityMYNNEDMF`: ERF fields to columns and back |

All column routines are `AMREX_GPU_HOST_DEVICE` and run one column per thread.  The
Fortran automatic arrays come from a per-column stack of work columns in a scratch
`FArrayBox`; boxes are processed in chunks of at most
`erf.mynnedmf.max_columns_per_chunk` columns to bound that scratch memory.

## Coupling

`erf.mynnedmf.coupling` chooses how the scheme acts on ERF's state:

- `diffusivity` (default): the scheme diagnoses the vertical eddy diffusivities of
  momentum, heat, moisture and TKE and the master length scale; ERF's own vertical
  diffusion and TKE equation (`ComputeQKESourceTerms`) use them.  WRF's diffusivities and
  length scale live on faces; ERF's are cell-centered, so each cell takes the mean of its
  two faces, which ERF averages back to faces.  The mass flux enters only through the
  plume statistics in `mym_length`.
- `tendency`: once per step, before the dycore (`ERF::Advance`, as for native SHOC), the
  scheme's own implicit column solve (`mynn_tendencies`, mass-flux transport included)
  and TKE prediction (`mym_predict`) update theta, the water species, the TKE and the
  horizontal velocities, as in WRF.  ERF's vertical diffusion, its surface fluxes in the
  diffusion terms, its vertical implicit solve and its PBL TKE sources are then off
  (`TurbChoice::pbl_owns_vertical_mixing`).  Moisture tendencies are converted from
  specific contents to ERF's mixing ratios as WRF's MYNN wrapper does; momentum
  tendencies are averaged from cells to faces.

## Options

`erf.mynnedmf.<name>`: `coupling` (`diffusivity` or `tendency`); after the WRF namelist
entries, with WRF's defaults:
`closure` (2.6), `mixlength` (1), `cloudpdf` (2), `edmf` (1), `edmf_mom` (1),
`edmf_tke` (0), `mixscalars` (0), `cloudmix` (1), `mixqt` (0), `icloud_bl` (1),
`scaleaware` (true); plus `max_columns_per_chunk` and `diagnostics` (keep the
exchange coefficients and plume profiles).

## Differences from WRF

- Physical constants are WRF's (`MYNNConstants`), e.g. von Kármán 0.4; ERF's surface layer
  uses 0.41.
- Not ported: top-down cloud mixing (`bl_mynn_topdown`), JPL downdrafts
  (`bl_mynn_edmf_dd`), chemistry mixing (`mynn_mix_chem`) and SPP stochastic
  perturbations; the first three are off by default in WRF.
- Where WRF reads past a column (`mym_length` integrations above the top, `GET_PBLH` in a
  column under 200 m deep, the environmental-subsidence surface term of `DMP_mf`), the
  port stops at the column top.
- The plume arrays of `DMP_mf` are not stored; plumes are marched with scalars, which
  reorders sums in the plume averages at roundoff.
- With the TKE carried by ERF, the first step does not reinitialize it (WRF's
  `INITIALIZE_QKE`).
- The state (`el`, `tsq`, `qsq`, `cov`, the subgrid clouds) is not checkpointed and is
  initialized afresh after a restart or a regrid.
