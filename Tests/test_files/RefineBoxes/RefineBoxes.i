# Static refinement boxes given by box-only refinement indicators (#5184).  The run makes the
#   grids and writes the initial plotfile only.
#
# Level 1 is made over two boxes, box1 and box2 (both max_level = 1), and level 2 over box3
#   (max_level = 2), which lies inside box2 with the proper-nesting buffer.  Every box is
#   aligned with the blocking factor, so the grids cover exactly the boxes.
erf.prob_name = "Scalar Advection/Diffusion"

erf.init_type = Uniform

max_step = 0

amrex.fpe_trap_invalid = 1

# PROBLEM SIZE & GEOMETRY
geometry.prob_extent =  1     1     0.25
amr.n_cell           = 32    32     8

geometry.is_periodic = 1 1 0

zlo.type = "SlipWall"
zhi.type = "SlipWall"

# TIME STEP CONTROL
erf.fixed_dt       = 1e-4

# DIAGNOSTICS & VERBOSITY
erf.v              = 1
amr.v              = 1

# REFINEMENT
amr.max_level       = 2
amr.ref_ratio_vect  = 2 2 1 2 2 1
amr.blocking_factor = 8
amr.n_error_buf     = 0

erf.refinement_indicators = box1 box2 box3

erf.box1.max_level = 1
erf.box1.in_box_lo = 0.125 0.125
erf.box1.in_box_hi = 0.375 0.375

erf.box2.max_level = 1
erf.box2.in_box_lo = 0.5   0.5
erf.box2.in_box_hi = 1.0   1.0

erf.box3.max_level = 2
erf.box3.in_box_lo = 0.625 0.625
erf.box3.in_box_hi = 0.875 0.875

erf.coupling_type = "OneWay"

# CHECKPOINT FILES
erf.check_int       = -1

# PLOTFILES
erf.plot_file_1     = plt
erf.plot_int_1      = 1
erf.plot_vars_1     = density rhoadv_0 x_velocity

# SOLVER CHOICE
erf.use_gravity = false

erf.dryscal_horiz_adv_type = "Centered_2nd"
erf.dryscal_vert_adv_type  = "Centered_2nd"

erf.les_type         = "None"
erf.molec_diff_type  = "None"

# PROBLEM PARAMETERS
prob.rho_0 = 1.0
prob.T_0   = 1.0
prob.A_0   = 1.0
prob.U_0   = 10.0
prob.V_0   = 5.0
prob.rad_0 = 0.125
prob.uRef  = 0.0
prob.prob_type = 11
