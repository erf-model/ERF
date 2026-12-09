# PBL_RibHeight_YSU over a heated surface.  The first-guess PBL height then sets
# the thermal excess of the corrector pass, so both bulk Richardson number
# kernels (first guess and corrector) reach the answer, 230.2 m (230.5 m without
# HGAMT in the theta solve).
FILE = PBL_RibHeight_YSU.i
erf.most.surf_temp_flux = 0.2
