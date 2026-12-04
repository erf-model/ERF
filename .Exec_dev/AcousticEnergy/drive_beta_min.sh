#!/bin/bash

# Map out beta min vs terrain slope for the meso-scale grid (erf.initial_dz = 1.0)
${PYTHON:-python3} find_beta_s_min.py --regime meso \
                   --np 1 --jobs 8 --stop-time 200.0

# Plot the results stored in csv (beta_s_min_meso.csv)
${PYTHON:-python3} find_beta_s_min.py --regime meso \
                   --plot-only


# Map out beta min vs terrain slope for the LES grid (erf.initial_dz = 10.0)
${PYTHON:-python3} find_beta_s_min.py --regime les \
                   --np 1 --jobs 8 --stop-time 200.0

# Plot the results stored in csv (beta_s_min_les.csv)
${PYTHON:-python3} find_beta_s_min.py --regime les \
                   --plot-only
