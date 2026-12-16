# Acoustic energy over a triangular ridge

A Gaussian acoustic pulse propagates over a triangular ridge on a terrain-following
grid. Gravity is off and the base state is uniform and at rest, so acoustics are the
only dynamics. A stable scheme keeps the volume-integrated acoustic energy bounded,
and an unstable one makes it grow. The drivers in this directory use that energy to
map stability limits against the terrain slope `s_x`:

* the minimum vertical off-centering `beta_s` with acoustic substepping, and
* the maximum time step `dt` without substepping.

The case uses the standard executable built in `ERF/Exec`, so there is nothing to
build here.

## Setup (`inputs_ridge`)

| | |
|---|---|
| Problem | `erf.prob_name = "Acoustic Energy"` |
| Domain | x in [-6400, 6400] m (periodic), y in [0, 400] m (periodic), z in [0, 6400] m; 128 x 4 x 128 cells |
| Vertical grid | stretched, `erf.initial_dz = 10` m (the "LES" grid); 1 m is the "meso" grid |
| Boundaries | `SlipWall` at the bottom and top |
| Terrain | `prob.custom_terrain_type = "TriangularRidge"`: z = s_x (a - \|x - x_r\|) for \|x - x_r\| < a, with s_x = `prob.ridge_slope = 0.5`, a = `prob.ridge_half_width = 1000` m and x_r = `prob.ridge_xc = 0` (500 m peak) |
| Base state | `erf.init_type = "uniform"`, theta_0 = 280 K, p_0 = 1e5 Pa (rho_0 = 1.244 kg/m^3, c_0 = 335 m/s) |
| Pulse | p' = 100 Pa and u' = 0.24 m/s, which is about p'/(rho_0 c_0), both Gaussian with a 500 m radius centered at (x, z) = (`prob.pert_xc`, `prob.pert_zc`) = (0, 2000) m. x is physical (divided by the map factor) for both the pulse and the ridge |
| Numerics | 3rd-order upwind advection, no diffusion or LES, `erf.beta_d = 0` |
| Time stepping | `RK3_NoSubstepping`, `erf.fixed_dt = 0.01`, `stop_time = 400` s (about 10 domain crossings). `erf.fixed_dt_cfl_limit = false`, so ERF keeps the given `dt` even above its CFL limit instead of lowering it to Courant 0.8; both sweeps depend on this |

Run it directly with

```
mpirun -n 1 /path/to/ERF/Exec/ERF3d.gnu.TEST.MPI.ex inputs_ridge
```

## Acoustic energy diagnostic

With `erf.acoustic_energy_data_log = <file>`, ERF writes the volume integral (over
all levels, including the terrain metric and map factors) of the linear acoustic
energy density

```
e_a = p'^2 / (2 rho_0 c_0^2) + rho_0 |u'|^2 / 2
```

where p' = p - p_0 is measured from the hydrostatic base state,
c_0^2 = gamma p_0 / rho_0, and u' = u - `erf.acoustic_energy_ref_vel` (default `0 0 0`).
A row is written every `erf.sum_interval` steps or `erf.sum_period` seconds, with
the columns `time Ea_pot Ea_kin Ea_tot P_heat p_mean dps_dt` (see the heating test below for P_heat and p_mean; dps_dt is the level-0 mean |dp/dt| in the lowest cells, WRF's noise measure).

## Scripts

You need Python 3 with numpy and matplotlib. The three plotting scripts share one
style (`PLOT_STYLE` in `find_beta_s_min.py`): they render text with LaTeX when a
`latex` binary is on the `PATH`, and with matplotlib's built-in mathtext otherwise,
so a TeX installation is optional.

### `fit_acoustic_energy.py`: growth rate of one run

Fits ln(E) against t by least squares, giving E ~ exp(sigma t). sigma < 0 means the
energy decays. The perturbation amplitude goes as exp(sigma t / 2).

```
python fit_acoustic_energy.py acoustic_energy.log [--tmin T] [--tmax T] [--column tot|pot|kin] [--no-plot] [--save FILE]
```

The sweep scripts below also import its fitting routine.

### `find_beta_s_min.py`: minimum stable `beta_s` with substepping

For each `s_x` this script finds the smallest `erf.beta_s` that keeps the run stable
with `RK3_ImplicitSubstep` and `erf.fixed_dt = --dt` (default 0.63 s). `--regime`
sets the grid and the theory curve used for the first guess and the plot:

| `--regime` | `erf.initial_dz` | Theory |
|---|---|---|
| `meso` | 1 m | large z: `beta_s = s_x^2` |
| `les` | 10 m | small z: `beta_s = s_x^2 / (s_x^2 + 2)` |

The search starts at the theoretical value. It steps down if the run is stable and
up if it is unstable (`--step`, which doubles each time) until the boundary is
bracketed, then bisects to `--tol`.

Outputs:
* `runs_<regime>/sx_<s_x>/beta_<beta_s>/`, one directory per run
* `beta_s_min_<regime>.csv`, with the columns `s_x, beta_s_min, beta_s_unstable, note`
* `beta_s_min_<regime>.png`, a plot of `s_x` against `beta_2 = (1 + beta_s)/2` with the theory curve

### `find_dt_max.py`: maximum stable `dt` without substepping

For each `s_x` this script finds the largest `erf.fixed_dt` that keeps the run stable
with `RK3_NoSubstepping` and `erf.initial_dz = --initial-dz` (default 10 m). The
search starts at `--dt-guess`. It brackets the boundary with a geometric factor
(`--factor`, squared each step), then bisects geometrically until
`dt_unstable/dt_max - 1 < --rtol`.

Outputs:
* `runs_dt/sx_<s_x>/dt_<dt>/`, one directory per run
* `dt_max.csv`, with the columns `s_x, dt_max, dt_unstable, courant, note`
* `dt_max.png`, a plot of `dt_max` against `s_x` with the analytical limit
  `dt = C / (c_0 sqrt((1/dx + s_x/dz)^2 + (1/dz)^2))` for C = 1 and 0.7

### When a run counts as unstable

Both searches count a run as unstable if any of these happens:

* ERF exits with a nonzero code, or the log stops before `stop_time`
* the energy becomes non-finite
* the energy exceeds `--kill-factor` x E(0) (default 10). The script kills the run as soon as this happens.
* the growth rate fitted over the last `--fit-frac` of the run (default 0.5)
  exceeds `--sigma-tol` (default 0)

`find_dt_max.py` adds one more requirement for the growth-rate test: the energy in
the fit window must also exceed (1 + `--growth-tol`) x E(0). This keeps a bounded
oscillation, such as the pulse reflecting off the terrain, from counting as growth.

Both searches assume that stability is monotonic in the parameter being searched.

### Options shared by both searches

| Option | Meaning |
|---|---|
| `--sx` | slopes to test (default 0.1 ... 0.8) |
| `--exe` | ERF executable (default: the first `ERF3d.*.ex` in `ERF/Exec`) |
| `--inputs` | inputs file (default `inputs_ridge`) |
| `--np`, `--mpirun` | ranks per run and the launcher (`--mpirun ''` runs the executable directly) |
| `--jobs` | how many `s_x` searches run at the same time |
| `--stop-time` | overrides `stop_time` from the inputs file |
| `--extra` | more ParmParse overrides passed to every run |
| `--csv`, `--plot` | output paths |
| `--plot-only` | replots an existing csv without running anything |

The scripts pass `prob.ridge_slope` (s_x), the time stepping type, `erf.fixed_dt`,
`erf.initial_dz`, `erf.beta_s` (for `find_beta_s_min.py`) and the energy log name
on the command line, so they override those settings in `inputs_ridge`.

Each run's verdict is cached in `result.json` in its run directory, so if you rerun
an interrupted sweep it picks up where it stopped. Delete the run directory to
force a recompute.

### `plot_beta_s_min.py`: meso and LES on one figure

Reads `beta_s_min_meso.csv` and `beta_s_min_les.csv` (`--csv_meso`, `--csv_les`)
and plots both against the small-z and large-z theory curves. It writes the figure to
`--plot` (default `beta_s_comp.png` in this directory). Pass `--show` to also open it
in a window.

## Drivers

`drive_beta_min.sh` runs `find_beta_s_min.py` for the `meso` regime and then the
`les` regime, each followed by a `--plot-only` replot.

`drive_dt_max.sh` runs `find_dt_max.py` and then replots.

Both use 8 concurrent searches with 1 rank each. The beta_s sweeps run to
`--stop-time 400` and the dt sweep to `--stop-time 40`. Set `PYTHON` to choose the
interpreter:

```
cd ERF/.Exec_dev/AcousticEnergy
PYTHON=~/.venv/bin/python ./drive_beta_min.sh
PYTHON=~/.venv/bin/python ./drive_dt_max.sh
```

A full sweep runs many 400 s simulations per slope, so expect it to take a while.

## Prescribed heating as an acoustic source (`inputs_heating`, erf-model/ERF#5648)

The same box without terrain, heated by a Gaussian theta tendency
Q = `prob.heat_amp` f(t) exp(-r^2 / `prob.heat_radius`^2) centered at
(`prob.heat_xc`, `prob.heat_zc`). f(t) switches on as sin^2 over `prob.heat_ramp_time`
and, with `prob.heat_period` > 0, oscillates with that period. The same Q reaches
(rho theta) by one of three paths:

| | |
|---|---|
| per substep (default) | the slow (rho theta) RHS, so every acoustic substep applies `dtau rho Q` |
| after step | `erf.custom_rhotheta_forcing_after_step = true`: `dt rho Q` once after the dycore, at fixed rho, where the microphysics heats |
| lagged | after step, plus `erf.lagged_mp_heating = true`: the last step's heating goes on the slow RHS and comes back out before this step's update (WRF's `h_diabatic`) |

`exact_heating.py` solves the linear problem exactly, mode by mode, and
`plot_heating.py` compares runs against it. The acoustic energy log gains two columns
with the custom forcing, the heating work `P_heat` and the domain-mean `p_mean`, which
the comparison removes, since net heating in a closed box raises the pressure
everywhere without being acoustic.

```
mpirun -n 1 ERF3d...ex inputs_heating prob.heat_period=0 prob.heat_ramp_time=10 stop_time=60 \
    erf.custom_rhotheta_forcing_after_step=true erf.lagged_mp_heating=true
python plot_heating.py --set heat_period=0 heat_ramp_time=10 \
    --run "per substep=run_sub" --run "after step=run_after" --run "lagged=run_lag"
```
