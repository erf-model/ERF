#!/bin/bash

# Map out the max stable fixed dt (no acoustic substepping) vs terrain slope
~/.venv/bin/python find_dt_max.py  \
                   --np 1 --jobs 8 --stop-time 40.0

# Plot the results stored in csv
~/.venv/bin/python find_dt_max.py  \
                   --plot-only
