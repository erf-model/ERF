# Dense Reference Test

`dense_reference_test.py` checks the matrix-free EnKF-SRF update in ERF against a dense matrix formulation.

## What it does

1. Reads the forecast ensemble members (`DA_Cycle_0/member_XX/plotfiles/plt00000`).
2. Builds the mean `xbar` and perturbations `X' = X - xbar`.
3. Forms `Y' = H X'` explicitly (H selects theta on the ROI with a stride, both taken from the inputs file).
4. Computes the update with dense matrices:
   - `A = Y'Y'^T/(N-1) + R`
   - `K = X'Y'^T/(N-1) A^-1`
   - `x_a = xbar + K d`
5. Compares `x_a` with the matrix-free result (`plt_xf_bar_updated`).
6. Prints, per variable, the max |diff|, the field max value and the relative difference.

## Outputs

- Dense updated mean plotfile.
- `plt_xf_bar_updated_diff`: dense minus matrix-free.

## How to run

```
python3 -I dense_reference_test.py --inputs-file FILE [--case-dir DIR] [--out-dir DIR]
```

Options:

- `--inputs-file` (required): ERF inputs file; the script reads `da.obs_roi_lo`, `da.obs_roi_hi` and `da.roi_stride_x/y/z` from it (stride defaults to 1)
- `--case-dir`: case directory (default: parent of the script directory)
- `--out-dir`: where outputs are written (default: script directory)
- `--da-iter`: DA cycle index (default: 0)
- `--fcst-plt`: forecast plotfile name (default: `plt00000`)
- `--obs-plt`: observation plotfile name (default: `plt03600`)

Needs only `numpy`. Run the matrix-free DA case first so its updated plotfile exists.
