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
| `ERF_MYNNEDMFUtils.H` | `esat_blend`, `qsat_blend` (WRF fits or ERF's correlation), `xl_blend`, `phim`, `phih` (WRF or ERF's Jimenez pair), `condensation_edmf`, `SCALE_AWARE`, `tridiag2` |
| `ERF_MYNNEDMFLevel2.H` | `GET_PBLH`, `mym_level2` |
| `ERF_MYNNEDMFLength.H` | `boulac_length`, `mym_length` |
| `ERF_MYNNEDMFInitialize.H` | `mym_initialize` |
| `ERF_MYNNEDMFTurbulence.H` | `mym_turbulence` |
| `ERF_MYNNEDMFPredict.H` | `mym_predict` |
| `ERF_MYNNEDMFCondensation.H` | `mym_condensation` |
| `ERF_MYNNEDMFMassFlux.H` | `DMP_mf` |
| `ERF_MYNNEDMFTendencies.H` | `mynn_tendencies`, `moisture_check`, `mynn_mix_scalar` (tracers) |
| `ERF_MYNNEDMFTopdown.H` | `topdown_cloudrad` |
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
  plume statistics in `mym_length`, so the plumes carry no heat or moisture: in a
  cumulus-topped layer (BOMEX) moisture collects under the mixed-layer top and the grid
  saturates, as with MYNN2.5.  Use `tendency` for moist convective boundary layers.
- `tendency`: once per step, before the dycore (`ERF::Advance`, as for native SHOC), the
  scheme's own implicit column solve (`mynn_tendencies`, mass-flux transport included)
  and TKE prediction (`mym_predict`) update theta, the water species, the TKE and the
  horizontal velocities, as in WRF.  ERF's vertical diffusion, its surface fluxes in the
  diffusion terms, its vertical implicit solve and its PBL TKE sources are then off
  (`TurbChoice::pbl_owns_vertical_mixing`).  Moisture tendencies are converted from
  specific contents to ERF's mixing ratios as WRF's MYNN wrapper does; momentum
  tendencies are averaged from cells to faces.  The cloud number concentrations `nc`, `ni`
  are mixed by the column solve (`mixscalars`, 1 in ERF), the passive scalars and the
  aerosol number `nn` by an eddy-diffusion solve with K_h (`mynn_mix_scalar`,
  `mix_tracers`); precipitating species are not mixed, as in WRF.  With `diagnostics`,
  the fluxes the solve applied (`mynn_tendencies`, eddy diffusion plus plume transport)
  are kept on the bottom face of each cell and plotted as `mynn_uw`, `mynn_vw`,
  `mynn_wthl`, `mynn_wqv`: the cell-averaged `Kmv`/`Khv` times the resolved gradient
  does not reproduce them, since the face diffusivities can alternate from face to face
  with the gradients alternating the other way.

## Radiation

With `icloud_bl > 0` (the default) the subgrid clouds reach the radiation as in WRF's
radiation driver (`IRadiation::set_subgrid_clouds`, `merge_subgrid_cloud`): RRTMGP takes
the scheme's cloud fraction where it has one, and both RRTMGP and Simple add the subgrid
liquid and ice where the grid holds almost none.  Radiation runs before the PBL scheme in a
step, so it sees the clouds of the previous step (none on the first step).

## Options

`erf.mynnedmf.<name>`: `coupling` (`diffusivity` or `tendency`), `thermo` (`erf` or `wrf`), `mix_tracers`, `topdown`; after the WRF namelist
entries, with WRF's defaults:
`closure` (2.6), `mixlength` (1), `cloudpdf` (2), `edmf` (1), `edmf_mom` (1),
`edmf_tke` (0), `mixscalars` (0), `cloudmix` (1), `mixqt` (0), `icloud_bl` (1),
`scaleaware` (true); plus `max_columns_per_chunk` and `diagnostics` (keep the
exchange coefficients, plume profiles and, with tendency coupling, the face fluxes).

## Differences from WRF

- `erf.mynnedmf.thermo = erf` (default): the saturation vapor pressure comes from ERF's
  correlation (`ERF_SaturationUtils.H`, `SolverChoice::saturation_method`) inside WRF's
  liquid/ice blend; phi_m, phi_h for the surface TKE condition are the surface layer's
  (`similarity_funs::calc_phi_m/h`), as `ComputeQKESourceTerms` uses; and the von Kármán
  constant (0.41), r_v, cpv and cliq are ERF's (`MYNNConstants::use_erf_values`).
  `thermo = wrf` (the default of `MYNNConstants`, used by the WRF comparisons) keeps WRF's
  fits and constants; WRF's phim/phih are the gradient functions of the Jimenez pair
  (`similarity_funs::calc_phi_m2/h2`).
- The latent heats of sublimation and fusion stay WRF's, which ERF does not define.
- Top-down mixing (`topdown_cloudrad`, `ERF_MYNNEDMFTopdown.H`) is a run-time option,
  `erf.mynnedmf.topdown` (a compile-time 0 in WRF), driven by ERF's radiative heating rates.
- Not ported: JPL downdrafts (`bl_mynn_edmf_dd`), chemistry mixing with emission and
  deposition (`mynn_mix_chem`; tracers are eddy-diffused, see Coupling) and SPP stochastic
  perturbations; the first two are off by default in WRF.
- Where WRF reads past a column (`mym_length` integrations above the top, `GET_PBLH` in a
  column 200 m deep or less, the environmental-subsidence surface term of `DMP_mf`, the
  entrainment efficiency of `topdown_cloudrad` with the PBL top or the strongest cooling
  in the top two cells), the port stops at the column top.
- `mym_condensation` keeps no subgrid clouds above the tropopause; in a column without one
  (shallower than 4 km, or with no stable layer) WRF cuts them off above the second level,
  which in ERF's often shallow domains (BOMEX: 4 km) would remove them altogether.  ERF runs
  apply no cutoff there (`MYNNConstants::wrf_tropopause_fallback = false`); the WRF
  comparisons keep WRF's fallback.
- The plume arrays of `DMP_mf` are not stored; plumes are marched with scalars, which
  reorders sums in the plume averages at roundoff.
- With the TKE carried by ERF, the first step does not reinitialize it (WRF's
  `INITIALIZE_QKE`).
- The state (`el`, `sh`, `sm`, `tsq`, `qsq`, `cov`, the subgrid clouds, the PBL height) is
  checkpointed (`MYNNEDMF_State`, `MYNNEDMF_Columns`).  A regrid carries it over where the
  old and new grids overlap (`MYNNEDMFState::ensure_storage`); each column has an
  `initialized` flag, and a column without state (the first step, newly refined, or a
  restart from a checkpoint without the state) is initialized on its own, as WRF does at
  `initflag`.  `ERF::ClearLevel` drops a level's state.
