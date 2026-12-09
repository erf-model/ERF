# PBL_RibHeight_YSU_Heated with vertical implicit diffusion turned off, so 100% of
# the YSU countergradient flux enters through explicit vertical diffusion: 230.0 m
# (would be 230.5 m without the explicit countergradient share; erf-model/ERF#5586).
FILE = PBL_RibHeight_YSU_Heated.i
erf.vert_implicit_fac = 0
