#!/bin/bash

# Map out the max stable fixed dt (no acoustic substepping) vs terrain slope
${PYTHON:-python3} find_dt_max.py  \
                   --np 1 --jobs 8 --stop-time 200.0

# Plot the results stored in csv
${PYTHON:-python3} find_dt_max.py  \
                   --plot-only
