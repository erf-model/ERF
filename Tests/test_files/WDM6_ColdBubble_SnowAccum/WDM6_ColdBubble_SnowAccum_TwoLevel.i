# WDM6_ColdBubble_SnowAccum on two levels: a fine patch over the bubble that stops short of
# the ground, so the rain number (RhoQ9) falls out through its bottom face and is refluxed
# into the coarse level.  The patch exists from t = 0: the Bubble initializer fills it from
# the whole-column background profile.
FILE = WDM6_ColdBubble_SnowAccum.i

amr.max_level              = 1
amr.ref_ratio              = 2
erf.refinement_indicators  = box1
erf.box1.in_box_lo         =  8000.   0.  300.
erf.box1.in_box_hi         = 12000. 400. 1500.
erf.plot_vars_1 = density theta temp qv qc qi qrain qsnow qgraup nc nr rain_accum snow_accum graupel_accum
