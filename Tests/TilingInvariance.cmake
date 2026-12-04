#=============================================================================
# Tiling and threading invariance suite (label "tiling")
#=============================================================================
# Each test runs one deck untiled on one thread, then with several MFIter tile
# sizes on one thread and with small tiles on several OpenMP threads, and requires
# every plotfile to equal the untiled one bit for bit (Tests/RunTilingInvariance.cmake).
#
#   ctest -L tiling
#
# runs the suite.  With the environment variable ERF_TILING_REFERENCE_EXE set to
# another erf_exec, typically a build of the code before a change,
#
#   ERF_TILING_REFERENCE_EXE=/path/to/old/erf_exec ctest -L tiling
#
# each test also requires that executable to give the same answer, so a change
# that is meant to enable tiling or threading can be shown to change no answers.
#
# The decks are chosen to reach the loops that tiling and threading work touches
# (gradp, momentum sources, vertical implicit diffusion, microphysics, the
# projection, average down and the coarse/fine fills, terrain, moving terrain,
# open boundaries).  The runtime options widen the decks where needed so that
# every tile size splits a box in each direction it limits, keeping the cell
# sizes of the deck so its time step stays stable.
#
# Not labelled "regression": the suite runs each deck six to ten times and is
# meant for an OpenMP build.  A plain "ctest" still runs it (labels select, they
# do not exclude); "ctest -LE tiling" leaves it out.

set(ERF_TILING_THREADS 4 CACHE STRING "OpenMP threads per rank in the tiling invariance tests")
set(ERF_TILING_REPEATS 2 CACHE STRING "Threaded runs per tiling invariance test")
set(ERF_TILING_DEFAULT_SIZES "1024000 8 8|8 8 1024000|4 4 4")

# Every conserved and primary field that the build provides; the plotfile writer
# drops the names a run does not have.
set(ERF_TILING_PLOT_VARS
    "density rhotheta rhoKE rhoadv_0 rhoQ1 rhoQ2 rhoQ3 rhoQ4 rhoQ5 rhoQ6 x_velocity y_velocity z_velocity pressure theta")

# add_test_tiling_invariance(<name> <test_files dir> <step>
#                            [RUNTIME_OPTIONS <inputs>] [VARYING <fields>]
#                            [TILE_SIZES <a b c|...>] [PLOT_VARS <extra fields>]
#                            [TILE_DEPENDENT_SUMS])
# <step> is the last step, written as the plotfile suffix ("00010"); the deck is
# run for that many steps and writes its plotfile there.  TILE_DEPENDENT_SUMS marks
# a deck whose answer depends on the tile size through AMReX's tiled sums in the
# MLMG solve; such a deck is compared at equal tile sizes instead
# (Tests/RunTilingInvariance.cmake says how).
function(add_test_tiling_invariance TEST_NAME TEST_FILES_DIR STEP)
    cmake_parse_arguments(ATI "TILE_DEPENDENT_SUMS" "RUNTIME_OPTIONS;VARYING;TILE_SIZES;PLOT_VARS" "" ${ARGN})
    if("${ATI_TILE_SIZES}" STREQUAL "")
        set(ATI_TILE_SIZES "${ERF_TILING_DEFAULT_SIZES}")
    endif()
    math(EXPR _nstep "${STEP}")

    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_options "max_step=${_nstep} erf.plot_int_1=${_nstep} erf.plot2d_int_1=-1 "
                 "'erf.plot_vars_1=${ERF_TILING_PLOT_VARS} ${ATI_PLOT_VARS}' ${ATI_RUNTIME_OPTIONS}")
    string(CONCAT _options ${_options})

    if(ERF_ENABLE_OPENMP)
        set(_threads ${ERF_TILING_THREADS})
    else()
        set(_threads 1)
    endif()
    math(EXPR _processors "${NP} * ${_threads}")

    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DPLTFILE=${STEP}"
        "-DTILE_SIZES=${ATI_TILE_SIZES}"
        "-DRUNTIME_OPTIONS=${_options}"
        "-DVARYING=${ATI_VARYING}"
        "-DOPENMP=${ERF_ENABLE_OPENMP}"
        "-DTHREADS=${ERF_TILING_THREADS}"
        "-DREPEATS=${ERF_TILING_REPEATS}"
        "-DTILE_DEPENDENT_SUMS=${ATI_TILE_DEPENDENT_SUMS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTilingInvariance.cmake)
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 1800
        PROCESSORS ${_processors}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "tiling")
endfunction()

if(NOT WIN32)
  # --- flat compressible ABL with a surface layer: dycore, gradp, momentum sources,
  #     advection, the LES and PBL closures (32^3 in 16 x 16 x 32 boxes)
  add_test_tiling_invariance(Tiling_ABL_MRF ABL_MRF_Tiling "00010"
      VARYING "x_velocity theta Kmv" PLOT_VARS "Kmv Khv")
  add_test_tiling_invariance(Tiling_ABL_Smagorinsky ABL_MRF_Tiling "00010"
      RUNTIME_OPTIONS "erf.pbl_type=None erf.most.pblh_calc=none erf.les_type=Smagorinsky erf.Cs=0.1"
      VARYING "x_velocity theta Kmv" PLOT_VARS "Kmv")
  add_test_tiling_invariance(Tiling_ABL_Deardorff ABL_MRF_Tiling "00010"
      RUNTIME_OPTIONS "erf.pbl_type=None erf.most.pblh_calc=none erf.les_type=Deardorff erf.Ck=0.1 prob.KE_0=0.1"
      VARYING "x_velocity theta rhoKE")
  add_test_tiling_invariance(Tiling_ABL_MYNN25 ABL_MRF_Tiling "00010"
      RUNTIME_OPTIONS "erf.pbl_type=MYNN25 erf.most.pblh_calc=MYNN25"
      VARYING "x_velocity theta Kmv" PLOT_VARS "Kmv Khv")
  add_test_tiling_invariance(Tiling_ABL_WENO5 ABL_MRF_Tiling "00010"
      RUNTIME_OPTIONS "erf.pbl_type=None erf.most.pblh_calc=none erf.les_type=Smagorinsky erf.Cs=0.1 erf.dycore_horiz_adv_type=WENO5 erf.dycore_vert_adv_type=WENO5 erf.dryscal_horiz_adv_type=WENO5 erf.dryscal_vert_adv_type=WENO5"
      VARYING "x_velocity theta")
  # The deck uses the local surface-layer averages (erf.most.average_policy = 1); this one
  # takes the default plane average, whose sums must not depend on the tile size
  add_test_tiling_invariance(Tiling_ABL_SurfacePlaneAverage ABL_MRF_Tiling "00010"
      RUNTIME_OPTIONS "erf.most.average_policy=0"
      VARYING "x_velocity theta Kmv" PLOT_VARS "Kmv Khv")

  # --- vertically implicit diffusion with saturation adjustment (ImplicitPre/Post)
  add_test_tiling_invariance(Tiling_ImplicitDiffusion ABL_MOST_IMP_DIFF "00010"
      RUNTIME_OPTIONS "amr.n_cell=32 32 51 geometry.prob_extent=320 320 1000"
      VARYING "x_velocity theta")

  # --- terrain: static fitted mesh with substepping and without, and moving terrain
  add_test_tiling_invariance(Tiling_Terrain_DensityCurrent DensityCurrent_detJ2 "00010"
      RUNTIME_OPTIONS "amr.n_cell=256 16 64 geometry.prob_hi=12800. 400. 3200."
      VARYING "x_velocity theta pressure")
  add_test_tiling_invariance(Tiling_Terrain_DensityCurrent_NoSub DensityCurrent_detJ2_nosub "00010"
      RUNTIME_OPTIONS "amr.n_cell=256 16 64 geometry.prob_hi=12800. 400. 3200."
      VARYING "x_velocity theta pressure")
  add_test_tiling_invariance(Tiling_MovingTerrain_Sub MovingTerrain_sub "00010"
      RUNTIME_OPTIONS "amr.n_cell=40 16 79 geometry.prob_extent=200. 80. 400."
      VARYING "x_velocity z_velocity")
  add_test_tiling_invariance(Tiling_MovingTerrain_NoSub MovingTerrain_nosub "00010"
      RUNTIME_OPTIONS "amr.n_cell=40 16 79 geometry.prob_extent=200. 80. 400."
      VARYING "x_velocity z_velocity")

  # --- terrain and AMR together (two levels, Smagorinsky)
  add_test_tiling_invariance(Tiling_TerrainHill_TwoLevel TerrainHill "00010"
      VARYING "x_velocity theta")
  # --- one-way coupling: the relax band of the coarse/fine fills (ERFFillPatcher)
  add_test_tiling_invariance(Tiling_TerrainHill_OneWay TerrainHill "00010"
      RUNTIME_OPTIONS "erf.coupling_type=OneWay erf.cf_width=4 erf.cf_set_width=0"
      VARYING "x_velocity theta")

  # --- moist physics
  add_test_tiling_invariance(Tiling_Moist_Kessler MoistBubble "00010"
      RUNTIME_OPTIONS "erf.moisture_model=Kessler amr.n_cell=200 16 100 geometry.prob_extent=20000.0 1600.0 10000.0"
      VARYING "theta rhoQ2")
  add_test_tiling_invariance(Tiling_Moist_SAM MoistBubble "00010"
      RUNTIME_OPTIONS "erf.moisture_model=SAM amr.n_cell=200 16 100 geometry.prob_extent=20000.0 1600.0 10000.0"
      VARYING "theta rhoQ2")
  add_test_tiling_invariance(Tiling_Moist_Morrison MoistBubble "00010"
      RUNTIME_OPTIONS "erf.moisture_model=Morrison amr.n_cell=200 16 100 geometry.prob_extent=20000.0 1600.0 10000.0"
      VARYING "theta rhoQ2")
  add_test_tiling_invariance(Tiling_SuperCell SuperCell_3D "00004"
      VARYING "theta z_velocity rhoQ1")

  # --- anelastic and pseudo-incompressible projections
  add_test_tiling_invariance(Tiling_Anelastic_Bubble FFTProjection_Bubble "00002"
      RUNTIME_OPTIONS "amr.n_cell=32 32 24 geometry.prob_hi=640.0 640.0 240.0 erf.use_fft=false"
      VARYING "theta z_velocity")
  add_test_tiling_invariance(Tiling_PI_StratifiedHill PseudoIncompressible_StratifiedHill "00010"
      TILE_SIZES "1024000 8 4|8 8 1024000|4 4 4"
      VARYING "x_velocity z_velocity" TILE_DEPENDENT_SUMS)

  # --- four levels with two-way coupling: average down, coarse/fine fills and faces
  add_test_tiling_invariance(Tiling_TwoWay_FourLevels TwoWay_FourLevels_PartialDepth "00003"
      RUNTIME_OPTIONS "prob.pert_deltaU=1.0 prob.pert_deltaV=1.0 prob.pert_ref_height=400.0 prob.bubble_dT=2.0 prob.bubble_x_c=0.0 prob.bubble_y_c=0.0 prob.bubble_z_c=400.0 prob.bubble_x_r=2000.0 prob.bubble_y_r=2000.0 prob.bubble_z_r=400.0"
      VARYING "rhotheta x_velocity y_velocity z_velocity" TILE_DEPENDENT_SUMS)

  # --- immersed terrain on two levels with the log-law share of the wall coarse face's flux in
  #     the coarse/fine fills (erf.cf_loglaw_fill)
  add_test_tiling_invariance(Tiling_Immersed_CFLogLaw ImmersedLES2LevHeatBalance "00020"
      RUNTIME_OPTIONS "erf.cf_loglaw_fill=true erf.if_cf_mismatch_warning=0.4 amr.n_cell=32 16 20 geometry.prob_hi=640.0 320.0 400.0 erf.box1.in_box_hi_indices_crse=11 15 4"
      VARYING "x_velocity theta" TILE_DEPENDENT_SUMS)

  # --- EB terrain with an EB surface layer: the cut-cell area and EB averages of
  #     MOSTAverage.  The deck is widened to four 16^3 boxes and given the ABL
  #     perturbations, so that its planes vary in x and the tiles split its boxes
  add_test_tiling_invariance(Tiling_EB_SurfaceLayer EB_SurfaceLayerActivation "00020"
      RUNTIME_OPTIONS "erf.check_int=-1 amr.n_cell=32 32 16 geometry.prob_hi=64 64 32 amr.max_grid_size=16 prob.pert_ref_height=20.0 prob.pert_deltaU=1.0 prob.pert_deltaV=1.0 prob.pert_periods_U=3.0 prob.pert_periods_V=2.0"
      VARYING "x_velocity y_velocity")

  # --- open lateral boundaries (PhysBCFunct, FillPatch)
  add_test_tiling_invariance(Tiling_InflowOutflow InflowOutflowOutflowFace "00010"
      VARYING "x_velocity density pressure")
endif()
