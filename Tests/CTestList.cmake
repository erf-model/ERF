# Have CMake discover the number of cores on the node
include(ProcessorCount)
ProcessorCount(PROCESSES)

# The general helpers (resolve_test_exe, setup_test, add_test_r, the abort tests ...), kept
# in their own file so that a parent project can include them too.
include("${CMAKE_CURRENT_LIST_DIR}/ERFTestHelpers.cmake")

#=============================================================================
# Functions for adding tests / Categories of tests
#=============================================================================
# EB MOST must own state and apply drag with a covered physical zlo SlipWall,
# including varying roughness, levels created later, and restarts from the
# historical physical-zlo owner.
set(TEST_NAME EB_SurfaceLayerActivation)
setup_test()
add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
    "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
    "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
    "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
    "-DNRANKS=${NP}"
    "-DTEST_EXE=$<TARGET_FILE:erf_exec>"
    "-DCHECKER=$<TARGET_FILE:erf_eb_surface_layer_activation_check>"
    "-DCONFIG=$<CONFIG>"
    "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
    "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
    -P ${PROJECT_SOURCE_DIR}/Tests/RunEBSurfaceLayerActivation.cmake)
set_tests_properties(${TEST_NAME} PROPERTIES
    TIMEOUT 1200 PROCESSORS ${NP} LABELS "regression"
    ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/embedded/simulation.log;${CURRENT_TEST_BINARY_DIR}/physical_restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/varying_drag.log;${CURRENT_TEST_BINARY_DIR}/varying_restart_state.log;${CURRENT_TEST_BINARY_DIR}/per_level_remade/simulation.log;${CURRENT_TEST_BINARY_DIR}/interpolated_remade/simulation.log")

# Rotated six-wall anelastic manufactured regression. Each case keeps a
# linear theta profile stationary and checks the full field inventory.
function(add_test_anelastic_wall_diffusion TEST_NAME TEST_AXIS)
    set(TEST_FILES_DIR "${TEST_NAME}")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_input "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=${ANELASTIC_WALL_DIFFUSION_CHECKER}"
        "-DPLOTFILE=${CURRENT_TEST_BINARY_DIR}/plt00002"
        "-DAXIS=${TEST_AXIS}"
        "-DTHETA_LO=300.0"
        "-DTHETA_HI=301.0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunAnelasticWallDiffusion.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;anelastic;wall-diffusion"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_checker_log}")
endfunction(add_test_anelastic_wall_diffusion)

# Two-level immersed-forcing case checked against the fluid-mass-weighted fine average
# (Tests/ImmersedAverageDownCheck.cpp). EXPECT_CHECKER_FAIL ON registers the leg that must fail
# the check (the plain average), so the test proves the check sees the difference.
function(add_test_immersed_average_down TEST_NAME TEST_FILES_DIR TOL EXPECT_CHECKER_FAIL RUNTIME_OPTIONS)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_input "${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${test_input}"
        "-DRUNTIME_OPTIONS=${RUNTIME_OPTIONS}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=$<TARGET_FILE:erf_immersed_average_down_check>"
        "-DPLOTFILE=${CURRENT_TEST_BINARY_DIR}/plt00005"
        "-DTOL=${TOL}"
        "-DEXPECT_CHECKER_FAIL=${EXPECT_CHECKER_FAIL}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunImmersedAverageDown.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1800
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;multilevel;immersed"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_checker_log}")
endfunction(add_test_immersed_average_down)

# Run a one- or two-level immersed-forcing case and check the fluid-mass-weighted mean theta of its
# plotfile against THETA0 (Tests/ImmersedCFHeatBalanceCheck.cpp); EXPECT_CHECKER_FAIL ON requires
# the check to fail (the explicit solid freeze), so the test proves the checker sees the difference;
# EXPECT_WARNING ON requires the coarse/fine surface-mismatch warning in the run's output;
# EXTRA_LABELS adds CTest labels (for example multilevel) to regression;immersed.
function(add_test_immersed_cf_heat_balance TEST_NAME TEST_FILES_DIR THETA0 TOL EXPECT_CHECKER_FAIL EXPECT_WARNING RUNTIME_OPTIONS EXTRA_LABELS)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_input "${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${test_input}"
        "-DRUNTIME_OPTIONS=${RUNTIME_OPTIONS}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=$<TARGET_FILE:erf_immersed_cf_heat_balance_check>"
        "-DPLOTFILE=${CURRENT_TEST_BINARY_DIR}/plt00020"
        "-DTHETA0=${THETA0}"
        "-DTOL=${TOL}"
        "-DEXPECT_CHECKER_FAIL=${EXPECT_CHECKER_FAIL}"
        "-DEXPECT_WARNING=${EXPECT_WARNING}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunImmersedCFHeatBalance.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1800
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;immersed;${EXTRA_LABELS}"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_checker_log}")
endfunction(add_test_immersed_cf_heat_balance)

# Run the flat-ground and immersed-plane decks of TEST_FILES_DIR (flat.i and plane.i, the plane on a
# cell face K_OFFSET cells above the domain bottom) and compare their profiles
# (Tests/ImmersedFlatEquivalenceCheck.cpp); EXPECT_CHECKER_FAIL ON requires the comparison to fail
# (the legacy wall law), so the test proves the checker sees the difference.
# RUNTIME_OPTIONS go to the plane run only, COMMON_OPTIONS to both runs.
function(add_test_immersed_flat_equivalence TEST_NAME TEST_FILES_DIR K_OFFSET TOL K_COUNT EXPECT_CHECKER_FAIL RUNTIME_OPTIONS COMMON_OPTIONS)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT_FLAT=${CURRENT_TEST_BINARY_DIR}/flat.i"
        "-DINPUT_PLANE=${CURRENT_TEST_BINARY_DIR}/plane.i"
        "-DRUNTIME_OPTIONS=${RUNTIME_OPTIONS}"
        "-DCOMMON_OPTIONS=${COMMON_OPTIONS}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=$<TARGET_FILE:erf_immersed_flat_equivalence_check>"
        "-DPLOTFILE_FLAT=${CURRENT_TEST_BINARY_DIR}/plt_flat00100"
        "-DPLOTFILE_PLANE=${CURRENT_TEST_BINARY_DIR}/plt_plane00100"
        "-DK_OFFSET=${K_OFFSET}"
        "-DTOL=${TOL}"
        "-DK_COUNT=${K_COUNT}"
        "-DEXPECT_CHECKER_FAIL=${EXPECT_CHECKER_FAIL}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunImmersedFlatEquivalence.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1800
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;immersed;rans"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_simulation_log}.flat;${test_checker_log}")
endfunction(add_test_immersed_flat_equivalence)

# Checker-driven Cloud Chamber tests.  The short run checks the exact initial
# conserved-state correction and a bounded early buoyant response; it
# intentionally avoids a fragile turbulent gold file.
function(add_test_cloud_chamber TEST_NAME MODE)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_input "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        "-DMODE=${MODE}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamber.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_checker_log}")
endfunction(add_test_cloud_chamber)

# Short physical-temperature chamber runs for the moisture configurations
# enabled by the typed Cloud Chamber allowlist. Each model requests only the
# species and diagnostics its active component map publishes.
function(add_test_cloud_chamber_bulk_model TEST_NAME MODEL)
    set(TEST_FILES_DIR "CloudChamber_Bulk")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(bulk_plot_vars "")
    if(MODEL STREQUAL "Kessler" OR MODEL STREQUAL "SAM_NoIce")
        set(bulk_plot_vars "qrain rain_accum")
    elseif(MODEL STREQUAL "SAM" OR MODEL STREQUAL "WSM6")
        set(bulk_plot_vars "qi qrain qsnow qgraup rain_accum snow_accum graupel_accum")
    elseif(MODEL STREQUAL "WDM6")
        set(bulk_plot_vars "qi qrain qsnow qgraup nc nn nr rain_accum snow_accum graupel_accum")
    elseif(MODEL STREQUAL "Morrison_NoIce")
        set(bulk_plot_vars "qrain nc nr rain_accum")
    elseif(MODEL STREQUAL "Morrison")
        set(bulk_plot_vars "qi qrain qsnow qgraup nc ni nr ns ng rain_accum snow_accum graupel_accum")
    elseif(NOT MODEL STREQUAL "Kessler_NoRain" AND
           NOT MODEL STREQUAL "SAM_NoPrecip_NoIce" AND
           NOT MODEL STREQUAL "MoistNoCondensation")
        message(FATAL_ERROR "No Cloud Chamber bulk plot mapping for ${MODEL}")
    endif()
    set(test_input "${CURRENT_TEST_BINARY_DIR}/CloudChamber_Bulk.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        "-DBULK_MODEL=${MODEL}"
        "-DBULK_PLOT_VARS=${bulk_plot_vars}"
        "-DBULK_BUDGET=0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberBulk.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;bulk-microphysics"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_checker_log}")
endfunction(add_test_cloud_chamber_bulk_model)

# Longer, dry-wall warm-rain case with a matching no-condensation control. The
# short bulk matrix above remains startup/initialization smoke coverage.
function(add_test_cloud_chamber_active_condensation TEST_NAME)
    set(TEST_FILES_DIR "CloudChamber_ActiveCondensation")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_input "${CURRENT_TEST_BINARY_DIR}/CloudChamber_ActiveCondensation.i")
    set(simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${simulation_log}"
        "-DCHECKER_LOG=${checker_log}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberActiveCondensation.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1300
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;bulk-microphysics;active-physics"
        ATTACHED_FILES_ON_FAIL "${simulation_log};${CURRENT_TEST_BINARY_DIR}/control.simulation.log;${checker_log}")
endfunction(add_test_cloud_chamber_active_condensation)

function(add_test_cloud_chamber_parser_reject TEST_NAME MODEL)
    cmake_parse_arguments(ADD_TEST_CCP "" "EXPECTED_TEXT" "" ${ARGN})
    set(expected_text "selected moisture model is unsupported")
    if(NOT "${ADD_TEST_CCP_EXPECTED_TEXT}" STREQUAL "")
        set(expected_text "${ADD_TEST_CCP_EXPECTED_TEXT}")
    endif()
    set(TEST_FILES_DIR "CloudChamber_ActiveCondensation")
    setup_test()
    set(test_input "${CURRENT_TEST_BINARY_DIR}/CloudChamber_ActiveCondensation.i")
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.parser.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DTEST_EXE=${CLOUD_CHAMBER_PARSER_CHECKER}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DEXPECTED_MODEL=${MODEL}"
        "-DEXPECTED_TEXT=${expected_text}"
        "-DLOG_FILE=${test_log}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberParserReject.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 180
        PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;configuration;parser-allowlist"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/positive.log;${test_log}")
endfunction(add_test_cloud_chamber_parser_reject)

# Legacy theta/qv path regression: keep the bulk enablement compatible with
# the original profile and per-face legacy wall keys.
function(add_test_cloud_chamber_bulk_legacy TEST_NAME MODEL)
    set(TEST_FILES_DIR "CloudChamber_Bulk_Legacy")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_input "${CURRENT_TEST_BINARY_DIR}/CloudChamber_Bulk_Legacy.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        "-DBULK_MODEL=${MODEL}"
        "-DBULK_PLOT_VARS="
        "-DBULK_BUDGET=0"
        "-DCHECKER_MODE=bulk_legacy"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberBulk.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;bulk-microphysics;legacy"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_checker_log}")
endfunction(add_test_cloud_chamber_bulk_legacy)

function(add_test_cloud_chamber_bulk_reject TEST_NAME MODEL BUDGET EXPECTED_TEXT)
    set(TEST_FILES_DIR "CloudChamber_Bulk")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_input "${CURRENT_TEST_BINARY_DIR}/CloudChamber_Bulk.i")
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_log}"
        "-DCHECKER_LOG=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        "-DBULK_MODEL=${MODEL}"
        "-DBULK_PLOT_VARS=qrain rain_accum"
        "-DBULK_BUDGET=${BUDGET}"
        "-DEXPECT_FAILURE=ON"
        "-DEXPECT_FAILURE_TEXT=${EXPECTED_TEXT}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberBulk.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 180
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;configuration"
        ATTACHED_FILES_ON_FAIL "${test_log}")
endfunction(add_test_cloud_chamber_bulk_reject)

# Gold-free TwoStream radiation regression: run a short SW + LW column case
# and verify the vertical structure of qsrc_sw / qsrc_lw in the plotfile
# (surface at k = 0, cooling to space from the top layer).
function(add_test_two_stream_radiation TEST_NAME PLTFILE)
    set(oneValueArgs "RUNTIME_OPTIONS" "SEB_PARITY_PLOTFILE" "SEB_PARITY_TOL" "SEB_NEST_LIKE_UNCOVERED"
                     "SEB_SKIN_TO_SURFACE_LAYER_FROM" "SEB_MOST_SURF_TEMP"
                     "SLM_SHORTWAVE_COMPONENTS" "SLM_SHORTWAVE_TOTAL")
    # CHECK_LEVELS is multi-value: as a one-value arg CMake's list semantics
    # split "0;1" into two arguments and only the first was ever seen, so the
    # fine level went unchecked and the test passed vacuously.
    set(multiValueArgs "CHECK_LEVELS" "DIAG_LEVELS" "SEB_CREATED_FROM" "SEB_REGRIDDED_FROM")
    cmake_parse_arguments(ADD_TEST_TSR "" "${oneValueArgs}" "${multiValueArgs}" ${ARGN})
    # Join with a comma, not a semicolon: a semicolon inside a -D argument is
    # split again when the COMMAND is built. The runner splits on the comma.
    set(tsr_check_levels "0")
    if(DEFINED ADD_TEST_TSR_CHECK_LEVELS)
        string(JOIN "," tsr_check_levels ${ADD_TEST_TSR_CHECK_LEVELS})
    endif()
    # Levels that must appear in the diagnostics CSV. Usually the same list, but a nested
    # patch is checked in the plotfile while writing no CSV row of its own: it never sweeps,
    # so it has no flux diagnostics to report.
    #
    # DEFINED, not truthiness: if(<var>) treats the string "0" as false, so a list of just
    # level 0 would silently fall back to the default.
    set(tsr_diag_levels "${tsr_check_levels}")
    if(DEFINED ADD_TEST_TSR_DIAG_LEVELS)
        string(JOIN "," tsr_diag_levels ${ADD_TEST_TSR_DIAG_LEVELS})
    endif()
    setup_test()
    # Optional second check: the prognostic surface state a refined run keeps on every
    # level must satisfy the relation average_down establishes -- each coarse cell holding
    # the mean of the fine cells above it. Only the decks that switch the prognostic SEB
    # on ask for this.
    set(tsr_seb_parity "")
    if(DEFINED ADD_TEST_TSR_SEB_PARITY_PLOTFILE AND NOT "${ADD_TEST_TSR_SEB_PARITY_PLOTFILE}" STREQUAL "")
        set(tsr_seb_parity "${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_TSR_SEB_PARITY_PLOTFILE}")
    endif()
    set(tsr_seb_tol "1.0e-8")
    if(DEFINED ADD_TEST_TSR_SEB_PARITY_TOL AND NOT "${ADD_TEST_TSR_SEB_PARITY_TOL}" STREQUAL "")
        set(tsr_seb_tol "${ADD_TEST_TSR_SEB_PARITY_TOL}")
    endif()
    # A shallow nest does not sweep: its skin runs on the parent's downwelling fluxes, so
    # it is compared with the coarse skin where no fine level covers it.
    set(tsr_seb_nest "")
    if(DEFINED ADD_TEST_TSR_SEB_NEST_LIKE_UNCOVERED AND NOT "${ADD_TEST_TSR_SEB_NEST_LIKE_UNCOVERED}" STREQUAL "")
        set(tsr_seb_nest "${ADD_TEST_TSR_SEB_NEST_LIKE_UNCOVERED}")
    endif()
    # With erf.radiation.seb_surface_layer_uses_skin: the 2D plotfile one step before
    # SEB_PARITY_PLOTFILE, whose skin the surface layer's t_surf must hold.
    set(tsr_seb_skin_sl "")
    if(DEFINED ADD_TEST_TSR_SEB_SKIN_TO_SURFACE_LAYER_FROM AND NOT "${ADD_TEST_TSR_SEB_SKIN_TO_SURFACE_LAYER_FROM}" STREQUAL "")
        set(tsr_seb_skin_sl "${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_TSR_SEB_SKIN_TO_SURFACE_LAYER_FROM}")
        # The deck's erf.most.pot_surf_temp: the t_surf of a surface layer left uncoupled.
        if(NOT DEFINED ADD_TEST_TSR_SEB_MOST_SURF_TEMP OR "${ADD_TEST_TSR_SEB_MOST_SURF_TEMP}" STREQUAL "")
            message(FATAL_ERROR "${TEST_NAME}: SEB_SKIN_TO_SURFACE_LAYER_FROM needs SEB_MOST_SURF_TEMP")
        endif()
        # It must be the deck's value, or the checker's guard against a vacuous pass compares
        # with the wrong temperature. Read it from the deck and stop here if they differ.
        file(STRINGS "${CURRENT_TEST_SOURCE_DIR}/${TEST_NAME}.i" tsr_pot_surf_lines
             REGEX "^[ \t]*erf\\.most\\.pot_surf_temp[ \t]*=")
        list(LENGTH tsr_pot_surf_lines tsr_pot_surf_count)
        if(NOT tsr_pot_surf_count EQUAL 1)
            message(FATAL_ERROR "${TEST_NAME}: the deck must set erf.most.pot_surf_temp exactly once "
                                "for SEB_MOST_SURF_TEMP to be checked against it")
        endif()
        string(REGEX REPLACE "^[^=]*=[ \t]*([^ \t#]+).*$" "\\1" tsr_pot_surf_deck "${tsr_pot_surf_lines}")
        if(NOT tsr_pot_surf_deck EQUAL ADD_TEST_TSR_SEB_MOST_SURF_TEMP)
            message(FATAL_ERROR "${TEST_NAME}: SEB_MOST_SURF_TEMP = ${ADD_TEST_TSR_SEB_MOST_SURF_TEMP} "
                                "is not the deck's erf.most.pot_surf_temp = ${tsr_pot_surf_deck}")
        endif()
    endif()
    # A level created mid-run: the three 2D plotfiles (initial, and the last two before
    # the level existed) the checker extrapolates the parent's surface from. Joined with a
    # comma for the same reason as CHECK_LEVELS.
    set(tsr_seb_created "")
    if(DEFINED ADD_TEST_TSR_SEB_CREATED_FROM)
        set(tsr_seb_created_paths "")
        foreach(created_plt ${ADD_TEST_TSR_SEB_CREATED_FROM})
            list(APPEND tsr_seb_created_paths "${CURRENT_TEST_BINARY_DIR}/${created_plt}")
        endforeach()
        string(JOIN "," tsr_seb_created ${tsr_seb_created_paths})
    endif()
    # A regrid that moves an existing fine level: the same three plotfiles, with the fine
    # level present in the last two on the grids the regrid replaces.
    set(tsr_seb_regridded "")
    if(DEFINED ADD_TEST_TSR_SEB_REGRIDDED_FROM)
        set(tsr_seb_regridded_paths "")
        foreach(regridded_plt ${ADD_TEST_TSR_SEB_REGRIDDED_FROM})
            list(APPEND tsr_seb_regridded_paths "${CURRENT_TEST_BINARY_DIR}/${regridded_plt}")
        endforeach()
        string(JOIN "," tsr_seb_regridded ${tsr_seb_regridded_paths})
    endif()
    set(tsr_slm_shortwave_components "")
    set(tsr_slm_shortwave_total "")
    if(DEFINED ADD_TEST_TSR_SLM_SHORTWAVE_COMPONENTS OR DEFINED ADD_TEST_TSR_SLM_SHORTWAVE_TOTAL)
        if(NOT DEFINED ADD_TEST_TSR_SLM_SHORTWAVE_COMPONENTS OR
           NOT DEFINED ADD_TEST_TSR_SLM_SHORTWAVE_TOTAL OR
           "${ADD_TEST_TSR_SLM_SHORTWAVE_COMPONENTS}" STREQUAL "" OR
           "${ADD_TEST_TSR_SLM_SHORTWAVE_TOTAL}" STREQUAL "")
            message(FATAL_ERROR
                "${TEST_NAME}: SLM_SHORTWAVE_COMPONENTS and SLM_SHORTWAVE_TOTAL must be given together")
        endif()
        set(tsr_slm_shortwave_components
            "${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_TSR_SLM_SHORTWAVE_COMPONENTS}")
        set(tsr_slm_shortwave_total
            "${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_TSR_SLM_SHORTWAVE_TOTAL}")
    endif()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_input "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=${TWO_STREAM_RADIATION_CHECKER}"
        "-DPLOTFILE=${CURRENT_TEST_BINARY_DIR}/${PLTFILE}"
        "-DRUNTIME_OPTIONS=${ADD_TEST_TSR_RUNTIME_OPTIONS}"
        "-DCHECK_LEVELS=${tsr_check_levels}"
        "-DDIAG_LEVELS=${tsr_diag_levels}"
        "-DSEB_PARITY_PLOTFILE=${tsr_seb_parity}"
        "-DSEB_PARITY_TOL=${tsr_seb_tol}"
        "-DSEB_NEST_LIKE_UNCOVERED=${tsr_seb_nest}"
        "-DSEB_SKIN_TO_SURFACE_LAYER_FROM=${tsr_seb_skin_sl}"
        "-DSEB_MOST_SURF_TEMP=${ADD_TEST_TSR_SEB_MOST_SURF_TEMP}"
        "-DSEB_CREATED_FROM=${tsr_seb_created}"
        "-DSEB_REGRIDDED_FROM=${tsr_seb_regridded}"
        "-DSLM_SHORTWAVE_COMPONENTS=${tsr_slm_shortwave_components}"
        "-DSLM_SHORTWAVE_TOTAL=${tsr_slm_shortwave_total}"
        "-DSEB_PARITY_CHECKER=${TWO_STREAM_SEB_PARITY_CHECKER}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamRadiation.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log};${test_checker_log}")
endfunction(add_test_two_stream_radiation)

# Run a two-stream deck with the surface energy balance's H and LE taken from the
# surface layer and from the scalar defaults, and check the balance removed the surface
# layer's fluxes from the ground (Tests/check_two_stream_seb_flux_source.py).
function(add_test_two_stream_seb_flux_source TEST_NAME)
    set(oneValueArgs "CHECKER_OPTIONS" "DT")
    cmake_parse_arguments(ADD_TEST_SEBFS "" "${oneValueArgs}" "" ${ARGN})
    set(_sebfs_dt "1.0")
    if(DEFINED ADD_TEST_SEBFS_DT AND NOT "${ADD_TEST_SEBFS_DT}" STREQUAL "")
        set(_sebfs_dt "${ADD_TEST_SEBFS_DT}")
    endif()
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_FLUX_SOURCE_CHECKER}"
        "-DSTEPS=10"
        "-DDT=${_sebfs_dt}"
        "-DHEAT_CAPACITY=2.0e4"
        "-DCHECKER_OPTIONS=${ADD_TEST_SEBFS_CHECKER_OPTIONS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBFluxSource.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/surface_layer/simulation.log;${CURRENT_TEST_BINARY_DIR}/defaults/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_way/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_flux_source)

# Two-stream radiation feeding Noah-MP on two levels: a fine level that runs Noah-MP on its
# own nested land file and sweeps its own columns, the same land under a nested patch that
# takes its radiation from level 0, a fine level without a land file, and a regrid that must
# stop (Tests/RunTwoStreamNoahMPLevels.cmake, Tests/check_two_stream_noahmp_levels.py).
function(add_test_two_stream_noahmp_levels TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLAND_DIR=${PROJECT_SOURCE_DIR}/Exec/RegTests/NoahMP_Ideal"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_NOAHMP_LEVELS_CHECKER}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamNoahMPLevels.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation;noahmp"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/own/simulation.log;${CURRENT_TEST_BINARY_DIR}/own/checker.log;${CURRENT_TEST_BINARY_DIR}/nested/simulation.log;${CURRENT_TEST_BINARY_DIR}/nested/checker.log;${CURRENT_TEST_BINARY_DIR}/interp/simulation.log;${CURRENT_TEST_BINARY_DIR}/interp/checker.log;${CURRENT_TEST_BINARY_DIR}/regrid/simulation.log")
endfunction(add_test_two_stream_noahmp_levels)

# The two-stream balance's skin and soil moisture both coupled to the surface layer, on the
# deck of TwoStream_SEBSurfaceLayerFluxes in twelve legs: the linear soil-water factor at the
# wilting point, at field capacity and in between; that soil as a Noah-MP soil type, bare
# (the soil resistance and pore humidity), with grassland at fraction 0 (which must match
# bare) and bare at the wilting point (which must not evaporate); under
# grassland (canopy and soil resistances), with Jarvis and Ball-Berry stomata, each with and
# without soil under the canopy; moist ground cooler than hot dry air in a light wind, whose
# latent heat must not alternate; and a one-step leg without erf.most.z0, whose
# job_info must record the tables' roughness
# (Tests/RunTwoStreamSEBMoisture.cmake, Tests/check_two_stream_seb_moisture.py).
function(add_test_two_stream_seb_moisture TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBSurfaceLayerFluxes")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBSurfaceLayerFluxes.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_MOISTURE_CHECKER}"
        "-DSTEPS=10"
        "-DDT=1.0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBMoisture.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/dry/simulation.log;${CURRENT_TEST_BINARY_DIR}/wet/simulation.log;${CURRENT_TEST_BINARY_DIR}/mid/simulation.log;${CURRENT_TEST_BINARY_DIR}/veg/simulation.log;${CURRENT_TEST_BINARY_DIR}/veg_bb/simulation.log;${CURRENT_TEST_BINARY_DIR}/veg_under/simulation.log;${CURRENT_TEST_BINARY_DIR}/veg_bb_under/simulation.log;${CURRENT_TEST_BINARY_DIR}/bare/simulation.log;${CURRENT_TEST_BINARY_DIR}/bare_f0/simulation.log;${CURRENT_TEST_BINARY_DIR}/bare_dry/simulation.log;${CURRENT_TEST_BINARY_DIR}/light_wind/simulation.log;${CURRENT_TEST_BINARY_DIR}/tables/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_moisture)

# The force-restore hydrology on the deck of TwoStream_SEBSurfaceLayerFluxes in five legs: the
# deep reservoir draining exactly toward field capacity with the deep temperature relaxing
# toward the skin; Kessler rain into a soil at porosity, which must take in the scheme's own
# accumulation, run off and close each column's water budget; that rain leg restarted
# half-way, which must match it (fcompare); and that rain leg with a second level made
# half-way, where the same checks hold on the finest data; and that two-level leg subcycled,
# where the rain the soil took in must match the accumulation on the finest data
# (Tests/RunTwoStreamSEBHydrology.cmake, Tests/check_two_stream_seb_hydrology.py).
function(add_test_two_stream_seb_hydrology TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBSurfaceLayerFluxes")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBSurfaceLayerFluxes.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_HYDROLOGY_CHECKER}"
        "-DDEEP_STEPS=10"
        "-DRAIN_STEPS=60"
        "-DDT=1.0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBHydrology.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/deep/simulation.log;${CURRENT_TEST_BINARY_DIR}/rain/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level_subcycled/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_hydrology)

# The surface heat capacity from the soil water (erf.radiation.seb_heat_capacity_from_soil_water,
# seb_soil_surface_heat_capacity in ERF_SimplifiedSEB.H) on the TwoStream_SEBSoilHeatCapacity deck:
# each column's capacity is 1 / C_G of Noilhan and Planton (1989) Eq. 9 with Noah-MP's soil
# properties at its deep water, and the balance uses that of the deep water at the start of the
# step; without the input, the one capacity of before; across a restart; on two levels; and with
# the soil categories of a wrfinput file (only with NetCDF and Python's netCDF4)
# (Tests/RunTwoStreamSEBSoilHeatCapacity.cmake,
# Tests/test_files/TwoStream_SEBSoilHeatCapacity/check_two_stream_seb_soil_heat_capacity.py).
function(add_test_two_stream_seb_soil_heat_capacity TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBSoilHeatCapacity")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_map_dir "")
    if(ERF_ENABLE_NETCDF)
        execute_process(COMMAND "${ERF_TEST_PYTHON}" -c "import netCDF4, numpy"
                        RESULT_VARIABLE _netcdf4_status OUTPUT_QUIET ERROR_QUIET)
        if(_netcdf4_status EQUAL 0)
            set(_map_dir "${CMAKE_CURRENT_SOURCE_DIR}/test_files/WRFInput_SEBTypeMaps")
        endif()
    endif()
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBSoilHeatCapacity.i"
        "-DMAP_DIR=${_map_dir}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilHeatCapacity/check_two_stream_seb_soil_heat_capacity.py"
        "-DSTEPS=10"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBSoilHeatCapacity.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/water/simulation.log;${CURRENT_TEST_BINARY_DIR}/fixed/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/map/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_soil_heat_capacity)

# The ground's albedo from the soil water (erf.radiation.seb_albedo_saturated) and, for the
# direct beam, from the sun's height (erf.radiation.seb_albedo_sun_angle; ERF_SEBSurfaceAlbedo.H)
# on the TwoStream_SEBAlbedo deck: both albedos of every column against the published formulas,
# the shortwave down read back from the net, a calendar sun, two levels, a nest on the ground, a
# canopy, and restarts (Tests/RunTwoStreamSEBAlbedo.cmake,
# Tests/test_files/TwoStream_SEBAlbedo/check_two_stream_seb_albedo.py).
function(add_test_two_stream_seb_albedo TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBAlbedo")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_files "${CMAKE_CURRENT_SOURCE_DIR}/test_files")
    set(_nest "TwoStream_PrognosticSEBShallowNestSurfaceLayer")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBAlbedo.i"
        "-DVEG_INPUT=${_files}/TwoStream_SEBLeafAreaDate/TwoStream_SEBLeafAreaDate.i"
        "-DNEST_INPUT=${_files}/${_nest}/${_nest}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${_files}/TwoStream_SEBAlbedo/check_two_stream_seb_albedo.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBAlbedo.cmake)
    # Each leg's logs, in the order of the run_in calls in Tests/RunTwoStreamSEBAlbedo.cmake:
    # a new leg there needs its name here.
    set(_logs "")
    foreach(_leg off wet calendar two_level veg_off veg veg_diffuse nest)
        list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/${_leg}/simulation.log")
    endforeach()
    foreach(_leg restart veg_restart)
        list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/${_leg}/checkpoint.log"
                          "${CURRENT_TEST_BINARY_DIR}/${_leg}/restart.log"
                          "${CURRENT_TEST_BINARY_DIR}/${_leg}/fcompare.log")
    endforeach()
    list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/checker.log")
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${_logs}")
endfunction(add_test_two_stream_seb_albedo)

# C1 of the surface soil water from the soil and its water (erf.radiation.seb_moisture_c1_from_soil,
# seb_surface_moisture_c1 in ERF_SimplifiedSEB.H) on the TwoStream_SEBSoilC1 deck: each column's
# C1 is Noilhan and Planton (1989) Eq. 19 with C1sat of their Table 2 at its surface water; the
# evaporation, and the snow's melt water through the hydrology, enter the surface layer times
# C1; without the input, C1 = 1; across a restart; on two levels; and with the soil categories
# of a wrfinput file (only with NetCDF and Python's netCDF4) (Tests/RunTwoStreamSEBSoilC1.cmake,
# Tests/test_files/TwoStream_SEBSoilC1/check_two_stream_seb_soil_c1.py).
function(add_test_two_stream_seb_soil_c1 TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBSoilC1")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_map_dir "")
    if(ERF_ENABLE_NETCDF)
        execute_process(COMMAND "${ERF_TEST_PYTHON}" -c "import netCDF4, numpy"
                        RESULT_VARIABLE _netcdf4_status OUTPUT_QUIET ERROR_QUIET)
        if(_netcdf4_status EQUAL 0)
            set(_map_dir "${CMAKE_CURRENT_SOURCE_DIR}/test_files/WRFInput_SEBTypeMaps")
        endif()
    endif()
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBSoilC1.i"
        "-DVEG_INPUT=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBLeafAreaDate/TwoStream_SEBLeafAreaDate.i"
        "-DMAP_DIR=${_map_dir}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilC1/check_two_stream_seb_soil_c1.py"
        "-DSTEPS=10"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBSoilC1.cmake)
    # Each leg's logs, in the order of the run_in calls in Tests/RunTwoStreamSEBSoilC1.cmake:
    # a new leg there needs its name here.
    set(_logs "")
    foreach(_leg on off melt_on melt_off veg_on veg_off veg_melt_on veg_melt_off veg_run two_level map
                 qmax_loam qmax_silt qmax_silt_loam)
        list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/${_leg}/simulation.log")
    endforeach()
    foreach(_leg map qmax_loam qmax_silt qmax_silt_loam)
        list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/${_leg}/make_wrfinput.log")
    endforeach()
    foreach(_leg restart veg_restart)
        list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/${_leg}/checkpoint.log" "${CURRENT_TEST_BINARY_DIR}/${_leg}/restart.log")
    endforeach()
    list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log" "${CURRENT_TEST_BINARY_DIR}/checker.log")
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${_logs}")
endfunction(add_test_two_stream_seb_soil_c1)

# The terrain's shadow and the slope (erf.topo_shading, erf.slope_rad) on the two-stream
# force-restore ground, on a ridge under a low sun: each column's net shortwave changes by the
# absorbed share of the change of its direct shortwave down; with erf.slope_rad alone no
# column is shaded and the factor is the incidence over the flat cosine; across a restart
# (Tests/RunTwoStreamSEBTerrainShading.cmake,
# Tests/test_files/TwoStream_SEBTerrainShading/check_two_stream_seb_terrain_shading.py).
function(add_test_two_stream_seb_terrain_shading TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBTerrainShading")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    # The RRTMGP pair needs RRTMGP's AMReX backend (netCDF) and its tables.
    set(_rrtmgp_input "")
    if(ERF_ENABLE_NETCDF AND _rrtmgp_seb_tables_found)
        set(_rrtmgp_input "${CURRENT_TEST_BINARY_DIR}/RRTMGP_SEBTerrainShading.i")
    endif()
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBTerrainShading.i"
        "-DRRTMGP_INPUT=${_rrtmgp_input}"
        "-DRRTMGP_ROOT=${PROJECT_SOURCE_DIR}/Submodules/RRTMGP"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBTerrainShading/check_two_stream_seb_terrain_shading.py"
        "-DSTEPS=4"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBTerrainShading.cmake)
    # Each leg's logs, in the order of the run_in calls in Tests/RunTwoStreamSEBTerrainShading.cmake:
    # a new leg there needs its name here.
    set(_logs "")
    foreach(_leg on off slope bld_on bld_off lev_on lev_off run rrtmgp_on rrtmgp_off rrtmgp_held)
        list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/${_leg}/simulation.log")
    endforeach()
    foreach(_leg restart rrtmgp_restart)
        foreach(_log checkpoint restart fcompare)
            list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/${_leg}/${_log}.log")
        endforeach()
    endforeach()
    list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/checker.log")
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 900
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${_logs}")
endfunction(add_test_two_stream_seb_terrain_shading)

# The leaf area index at the model date (erf.radiation.seb_leaf_area_index_follows_date,
# noahmp_leaf_area_index_at in ERF_NoahMPVegetationTable.H) on the TwoStream_SEBLeafAreaDate
# deck: each plotfile's value is Noah-MP's monthly table interpolated to the model date, in
# both hemispheres and on two levels; a step restarted at a later date takes that date's
# value, bit for bit as with the value given as a constant; and across a restart
# (Tests/RunTwoStreamSEBLeafAreaDate.cmake,
# Tests/test_files/TwoStream_SEBLeafAreaDate/check_two_stream_seb_leaf_area_date.py).
function(add_test_two_stream_seb_leaf_area_date TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBLeafAreaDate")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBLeafAreaDate.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBLeafAreaDate/check_two_stream_seb_leaf_area_date.py"
        "-DSTEPS=10"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBLeafAreaDate.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/date/simulation.log;${CURRENT_TEST_BINARY_DIR}/jump/simulation.log;${CURRENT_TEST_BINARY_DIR}/fixed/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_leaf_area_date)

# The force-restore snow layer (erf.radiation.seb_snow_enable, ERF_ForceRestoreSnow.H) on the
# TwoStream_SEBSnow deck: without snow, where the answers must be those of the deck without
# the snow layer (fcompare); a 50 kg/m^2 snowpack melting, which must hold the surface at
# 273.16 K, close each cell's snow budget, sublimate the covered fraction of the evaporation
# and absorb the shortwave of the albedo with snow; 1 kg/m^2 melting in one step, which must
# leave the surface colder than bare ground by L_f (melt + sublimation) / C_s and the soil
# wetter by the snow's water; the seb_ground_heat_flux output of the bare, melting and
# one-step legs, which must be C_s (2 pi / tau) (T_s - T_deep) of the plotfile one step
# earlier; the melting leg restarted half-way, which must match it (fcompare); the
# melting leg with a second level made half-way; the melting leg under a canopy
# (seb_vegetation_type); and the melting leg with the snow roughness
# (seb_snow_roughness), whose z0 must follow Douville et al. (1995) Eqs. 9-10, also after
# a restart, on two levels, and back to the snow-free value on a restart without the input;
# and the melting leg with the snow density, albedo and heat capacity
# (seb_snow_ageing_enable, Douville et al. 1995 Eqs. 13-19 and 24), also after a restart,
# under a partial canopy and on two levels; and that leg under the partial canopy with the
# masking of the snow by the canopy (seb_snow_canopy_masking, Eqs. 20-23), also after a restart
# (Tests/RunTwoStreamSEBSnow.cmake,
# Tests/test_files/TwoStream_SEBSnow/check_two_stream_seb_snow.py).
function(add_test_two_stream_seb_snow TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBSnow")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBSnow.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_SNOW_CHECKER}"
        "-DSTEPS=10"
        "-DDT=1.0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBSnow.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/bare/simulation.log;${CURRENT_TEST_BINARY_DIR}/no_snow/simulation.log;${CURRENT_TEST_BINARY_DIR}/no_snow/fcompare.log;${CURRENT_TEST_BINARY_DIR}/melt/simulation.log;${CURRENT_TEST_BINARY_DIR}/full_melt/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log;${CURRENT_TEST_BINARY_DIR}/ageing/simulation.log;${CURRENT_TEST_BINARY_DIR}/ageing_restart/restart.log;${CURRENT_TEST_BINARY_DIR}/ageing_restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/ageing_veg/simulation.log;${CURRENT_TEST_BINARY_DIR}/ageing_two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/canopy/simulation.log;${CURRENT_TEST_BINARY_DIR}/canopy_cold/simulation.log;${CURRENT_TEST_BINARY_DIR}/canopy_restart/restart.log;${CURRENT_TEST_BINARY_DIR}/canopy_restart/fcompare.log")
endfunction(add_test_two_stream_seb_snow)

# The snow's own vapor flux of the force-restore surface
# (erf.radiation.seb_snow_direct_sublimation, ERF_ForceRestoreSnow.H, ERF_SkinMoistureFlux.H)
# on the TwoStream_SEBSnowSublimation deck, a snowpack on a closed canopy over a soil at its
# wilting point: the snow takes the whole vapor flux where the form without the input gives
# none (the old against the new), at most the snow there is over a step; frost forms on it
# and goes to the soil; with a moist soil the soil column loses the flux less the snow's
# part; with the canopy masking the snow lies on the open part; across a restart (fcompare)
# and on two levels (Tests/RunTwoStreamSEBSnowSublimation.cmake,
# Tests/test_files/TwoStream_SEBSnowSublimation/check_two_stream_seb_snow_sublimation.py).
function(add_test_two_stream_seb_snow_sublimation TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBSnowSublimation")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBSnowSublimation.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_SNOW_SUBLIMATION_CHECKER}"
        "-DSTEPS=10"
        "-DDT=1.0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBSnowSublimation.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/direct/simulation.log;${CURRENT_TEST_BINARY_DIR}/old/simulation.log;${CURRENT_TEST_BINARY_DIR}/limit/simulation.log;${CURRENT_TEST_BINARY_DIR}/frost/simulation.log;${CURRENT_TEST_BINARY_DIR}/frost_old/simulation.log;${CURRENT_TEST_BINARY_DIR}/wet/simulation.log;${CURRENT_TEST_BINARY_DIR}/masking/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/checkpoint.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_snow_sublimation)

# The water on the leaves of the force-restore surface (erf.radiation.seb_canopy_interception,
# ERF_ForceRestoreCanopyWater.H; Noilhan and Planton 1989, Sec. 5) on the
# TwoStream_SEBCanopyWater deck: with dry leaves and no rain the answers are those without
# the reservoir (fcompare), also with C1 from the soil and without a canopy; a restart across
# the input prints its NOTE once; wet leaves dry and the soil loses only the rest of E; full leaves
# give all of E; dew is held on the leaves and not by the soil; Kessler rain fills the leaves
# by the vegetated fraction, they drip, and the budgets of the leaves and of the column close
# each step, also with Ball-Berry stomata, with C1 from the soil, across a restart (fcompare)
# and on two levels (Tests/RunTwoStreamSEBCanopyWater.cmake,
# Tests/test_files/TwoStream_SEBCanopyWater/check_two_stream_seb_canopy_water.py).
function(add_test_two_stream_seb_canopy_water TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBCanopyWater")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBCanopyWater.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_CANOPY_WATER_CHECKER}"
        "-DSTEPS=10"
        "-DRAIN_STEPS=60"
        "-DDT=1.0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBCanopyWater.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1800
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/off/simulation.log;${CURRENT_TEST_BINARY_DIR}/idle/simulation.log;${CURRENT_TEST_BINARY_DIR}/evap/simulation.log;${CURRENT_TEST_BINARY_DIR}/wet/simulation.log;${CURRENT_TEST_BINARY_DIR}/dew/simulation.log;${CURRENT_TEST_BINARY_DIR}/dew_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/rain/simulation.log;${CURRENT_TEST_BINARY_DIR}/rain_bb/simulation.log;${CURRENT_TEST_BINARY_DIR}/rain_c1/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/idle/fcompare.log;${CURRENT_TEST_BINARY_DIR}/evap_c1/simulation.log;${CURRENT_TEST_BINARY_DIR}/off_c1/simulation.log;${CURRENT_TEST_BINARY_DIR}/idle_c1/simulation.log;${CURRENT_TEST_BINARY_DIR}/off_bare_c1/simulation.log;${CURRENT_TEST_BINARY_DIR}/idle_bare_c1/simulation.log;${CURRENT_TEST_BINARY_DIR}/idle_c1/fcompare.log;${CURRENT_TEST_BINARY_DIR}/idle_bare_c1/fcompare.log;${CURRENT_TEST_BINARY_DIR}/restart_new/restart.log;${CURRENT_TEST_BINARY_DIR}/restart_drop/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_canopy_water)

# The force-restore soil ice of the two-stream surface energy balance, on the
# TwoStream_SEBSoilIce deck: cold soil without and with the soil ice, where the surface and
# deep water must freeze at the rates of Boone et al. (2000) Eqs. 9-10 with the latent heat
# in T_s and T_deep and each layer's water kept; deep ice beyond the depth limit (Eq. 13);
# the freezing leg restarted half-way, which must match it (fcompare), and on two levels;
# warm soil, the same with and without the soil ice when there is no ice (fcompare), and
# melting when there is; under snow (Eq. 8), also with the snow in the heat capacity of the
# surface (Eq. 1) and restarted half-way, and under a canopy (Eqs. 11 and 17); and with
# drainage toward the field capacity of the pores the ice leaves (Eq. 17a)
# (Tests/RunTwoStreamSEBSoilIce.cmake,
# Tests/test_files/TwoStream_SEBSoilIce/check_two_stream_seb_soil_ice.py).
function(add_test_two_stream_seb_soil_ice TEST_NAME)
    set(TEST_FILES_DIR "TwoStream_SEBSoilIce")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TwoStream_SEBSoilIce.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_SOIL_ICE_CHECKER}"
        "-DSTEPS=10"
        "-DDT=1.0"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBSoilIce.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/cold_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/freeze/simulation.log;${CURRENT_TEST_BINARY_DIR}/deep_limit/simulation.log;${CURRENT_TEST_BINARY_DIR}/drain_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/drain/simulation.log;${CURRENT_TEST_BINARY_DIR}/warm_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/warm_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/veg_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/veg_ice0/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/checkpoint.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/warm_on/fcompare.log;${CURRENT_TEST_BINARY_DIR}/melt/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_freeze/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_melt_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_melt/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_heat_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_heat_freeze/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_heat_restart/checkpoint.log;${CURRENT_TEST_BINARY_DIR}/snow_heat_restart/restart.log;${CURRENT_TEST_BINARY_DIR}/snow_heat_restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/veg_freeze/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_soil_ice)

# The land mask in the two-stream force-restore balance: the case's deck with erf.is_land = 1
# and = 0. A water column must keep its skin and soil water, be left out of the means, and
# give the sweep the surface layer's sea surface temperature as the longwave boundary
# (Tests/RunTwoStreamSEBLandMask.cmake, test_files/TwoStream_SEBLandMask/check_land_mask.py).
function(add_test_two_stream_seb_land_mask TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_SEB_LAND_MASK_CHECKER}"
        "-DSTEPS=10"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTwoStreamSEBLandMask.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;radiation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/land/simulation.log;${CURRENT_TEST_BINARY_DIR}/water/simulation.log;${CURRENT_TEST_BINARY_DIR}/nest/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_two_stream_seb_land_mask)

function(add_test_cloud_chamber_parity TEST_NAME)
    set(TEST_FILES_DIR "CloudChamber_SatAdj")
    if (ARGC GREATER 1)
        set(TEST_FILES_DIR "${ARGV1}")
    endif()
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberParity.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/budget_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/budget_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/parity.log")
endfunction(add_test_cloud_chamber_parity)

# Run the deck in test_files/<TEST_FILES_DIR> on a single box (one rank) and on a split
# BoxArray (ERF_TEST_NRANKS ranks) and compare the two plotfiles PLTFILE with fcompare.
# COMMON_OPTIONS go to both runs, REFERENCE_OPTIONS must make the grid a single box and
# SPLIT_OPTIONS give the split (the deck's own grid when empty).
function(add_test_box_parity TEST_NAME TEST_FILES_DIR PLTFILE)
    set(oneValueArgs "COMMON_OPTIONS" "REFERENCE_OPTIONS" "SPLIT_OPTIONS" "FCOMPARE_RTOL" "FCOMPARE_ATOL" "DATALOG" "DATALOG_SIGDIGITS")
    cmake_parse_arguments(ADD_TEST_BP "" "${oneValueArgs}" "" ${ARGN})
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(_fcompare_rtol "${ERF_TEST_FCOMPARE_RTOL}")
    set(_fcompare_atol "${ERF_TEST_FCOMPARE_ATOL}")
    if(NOT "${ADD_TEST_BP_FCOMPARE_RTOL}" STREQUAL "")
        set(_fcompare_rtol "${ADD_TEST_BP_FCOMPARE_RTOL}")
    endif()
    if(NOT "${ADD_TEST_BP_FCOMPARE_ATOL}" STREQUAL "")
        set(_fcompare_atol "${ADD_TEST_BP_FCOMPARE_ATOL}")
    endif()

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
        "-DPLTFILE=${PLTFILE}"
        "-DRTOL=${_fcompare_rtol}"
        "-DATOL=${_fcompare_atol}"
        "-DCOMMON_OPTIONS=${ADD_TEST_BP_COMMON_OPTIONS}"
        "-DREFERENCE_OPTIONS=${ADD_TEST_BP_REFERENCE_OPTIONS}"
        "-DSPLIT_OPTIONS=${ADD_TEST_BP_SPLIT_OPTIONS}"
        "-DDATALOG=${ADD_TEST_BP_DATALOG}"
        "-DDATALOG_SIGDIGITS=${ADD_TEST_BP_DATALOG_SIGDIGITS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunBoxParity.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;box-parity"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/one_box/simulation.log;${CURRENT_TEST_BINARY_DIR}/split/simulation.log;${CURRENT_TEST_BINARY_DIR}/parity.log")
endfunction(add_test_box_parity)

# Run a deck and require the integral of QUANTITY that ERF prints ("MASS", "RHO SCALAR" or
# "RHO QTOTAL"; the composite one on several levels) to be the same at the start and the end of
# the run (see Tests/RunConservation.cmake).  TEST_FILES_DIR names the test_files directory,
# whose deck is <TEST_FILES_DIR>.i; OPTIONS are added to the run.  The integral must agree to
# 12 significant digits in double precision; a single-precision build accumulates roundoff of
# up to 6e-6 relative over these runs, so there it must agree to 5.
function(add_test_conservation TEST_NAME TEST_FILES_DIR QUANTITY)
    set(oneValueArgs "OPTIONS")
    cmake_parse_arguments(ADD_TEST_CONS "" "${oneValueArgs}" "" ${ARGN})
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    if(ERF_PRECISION STREQUAL "SINGLE")
        set(digits 5)
    else()
        set(digits 12)
    endif()

    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DQUANTITY=${QUANTITY}"
        "-DDIGITS=${digits}"
        "-DUNITS=2"
        "-DOPTIONS=${ADD_TEST_CONS_OPTIONS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunConservation.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;conservation"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/simulation.log")
endfunction(add_test_conservation)

# Run the pseudo-incompressible deck in test_files/<TEST_FILES_DIR> and require the last
# "PI DRIFT" it prints, max |rho theta - rho0 theta0| / (rho0 theta0), to be below 10^MAX_EXP
function(add_test_pi_drift TEST_NAME TEST_FILES_DIR MAX_EXP)
    # EXPECT_ABOVE: the drift must not be below 10^MAX_EXP; LABELS: CTest labels added to regression
    # LABELS is a list ("immersed;multilevel"), so it is a multi-value argument; as a one-value
    # argument only its first label would be kept
    set(oneValueArgs "OPTIONS")
    set(multiValueArgs "LABELS")
    cmake_parse_arguments(ADD_TEST_PID "EXPECT_ABOVE" "${oneValueArgs}" "${multiValueArgs}" ${ARGN})
    if(ADD_TEST_PID_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "add_test_pi_drift(${TEST_NAME}): unknown argument: ${ADD_TEST_PID_UNPARSED_ARGUMENTS}")
    endif()
    set(_pid_labels "regression")
    list(APPEND _pid_labels ${ADD_TEST_PID_LABELS})
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DMAX_EXP=${MAX_EXP}"
        "-DEXPECT_ABOVE=${ADD_TEST_PID_EXPECT_ABOVE}"
        "-DOPTIONS=${ADD_TEST_PID_OPTIONS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunPIDrift.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "${_pid_labels}"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/simulation.log")
endfunction(add_test_pi_drift)

# Run the deck in test_files/<TEST_FILES_DIR> twice, once with a diagnostic off and once
# with it on, and require PLTFILE to be identical bit for bit.  This is the harness for
# "turning this output on does not change the answer": OFF_OPTIONS and ON_OPTIONS are the
# two option sets, COMMON_OPTIONS go to both, and REQUIRE_ON_FILE names a file the on leg
# must write and the off leg must not, so a misspelled option cannot pass as agreement.
# FCOMPARE_RTOL is for an option that changes the answer by roundoff: PLTFILE must agree to that
# relative tolerance and must not be identical.
function(add_test_option_parity TEST_NAME TEST_FILES_DIR PLTFILE)
    set(oneValueArgs "COMMON_OPTIONS" "OFF_OPTIONS" "ON_OPTIONS" "REQUIRE_ON_FILE" "RUN_TIMEOUT" "FCOMPARE_RTOL")
    cmake_parse_arguments(ADD_TEST_OP "" "${oneValueArgs}" "" ${ARGN})
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(_run_timeout 600)
    set(_ctest_timeout 600)
    if(DEFINED ADD_TEST_OP_RUN_TIMEOUT)
        set(_run_timeout "${ADD_TEST_OP_RUN_TIMEOUT}")
        math(EXPR _ctest_timeout "2 * ${_run_timeout} + 600")
    endif()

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
        "-DPLTFILE=${PLTFILE}"
        "-DRUN_TIMEOUT=${_run_timeout}"
        "-DCOMMON_OPTIONS=${ADD_TEST_OP_COMMON_OPTIONS}"
        "-DOFF_OPTIONS=${ADD_TEST_OP_OFF_OPTIONS}"
        "-DON_OPTIONS=${ADD_TEST_OP_ON_OPTIONS}"
        "-DREQUIRE_ON_FILE=${ADD_TEST_OP_REQUIRE_ON_FILE}"
        "-DFCOMPARE_RTOL=${ADD_TEST_OP_FCOMPARE_RTOL}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunOptionParity.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT ${_ctest_timeout}
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;option-parity"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/option_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/option_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/parity.log")
endfunction(add_test_option_parity)

# Stable flow over a steep ridge with Smagorinsky2D (Tests/test_files/Smag2D_Ridge), driven by
# Tests/RunSmag2DRidge.cmake in one of three modes: "steep" (the WRF slope limiter at a time
# step the unlimited closure does not survive), "check" (the diffusive time-step warning fires
# and leaves the answer unchanged) and "limit" (erf.diffusive_dt_limit sets and bounds dt).
function(add_test_smag2d_ridge TEST_NAME MODE PLTFILE)
    set(oneValueArgs "OPTIONS" "CONTROL_OPTIONS" "ALPHA_MIN" "WMAX" "DIFFUSIVE_CFL"
                     "REF_DIFFUSIVE_DT_LO" "REF_DIFFUSIVE_DT_HI")
    cmake_parse_arguments(ADD_TEST_SR "" "${oneValueArgs}" "" ${ARGN})
    set(TEST_FILES_DIR Smag2D_Ridge)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMODE=${MODE}"
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/Smag2D_Ridge.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DPLTFILE=${PLTFILE}"
        "-DOPTIONS=${ADD_TEST_SR_OPTIONS}"
        "-DCONTROL_OPTIONS=${ADD_TEST_SR_CONTROL_OPTIONS}"
        "-DALPHA_MIN=${ADD_TEST_SR_ALPHA_MIN}"
        "-DWMAX=${ADD_TEST_SR_WMAX}"
        "-DDIFFUSIVE_CFL=${ADD_TEST_SR_DIFFUSIVE_CFL}"
        "-DREF_DIFFUSIVE_DT_LO=${ADD_TEST_SR_REF_DIFFUSIVE_DT_LO}"
        "-DREF_DIFFUSIVE_DT_HI=${ADD_TEST_SR_REF_DIFFUSIVE_DT_HI}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunSmag2DRidge.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 2400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/steep/simulation.log;${CURRENT_TEST_BINARY_DIR}/control/simulation.log;${CURRENT_TEST_BINARY_DIR}/check_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/check_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/parity.log;${CURRENT_TEST_BINARY_DIR}/limit/simulation.log")
endfunction(add_test_smag2d_ridge)

# Stable flow over a steep ridge with Smagorinsky2D + MRF (Tests/test_files/Terrain_Stress_Ridge,
# erf-model/ERF#4214), driven by Tests/RunTerrainStressRidge.cmake.  MODE "survive" runs OPTIONS
# and requires a finished, bounded run; CONTROL_OPTIONS, when given, must start and then fail.
# MODE "agree" runs ON_OPTIONS and OFF_OPTIONS, which must agree within RTOL/ATOL and differ.
function(add_test_terrain_stress_ridge TEST_NAME MODE PLTFILE)
    set(oneValueArgs "OPTIONS" "CONTROL_OPTIONS" "WMAX" "RUN_TIMEOUT" "ON_OPTIONS" "OFF_OPTIONS"
                     "RTOL" "ATOL")
    cmake_parse_arguments(ADD_TEST_TSR "" "${oneValueArgs}" "" ${ARGN})
    set(TEST_FILES_DIR Terrain_Stress_Ridge)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(_run_timeout 1200)
    if(NOT "${ADD_TEST_TSR_RUN_TIMEOUT}" STREQUAL "")
        set(_run_timeout "${ADD_TEST_TSR_RUN_TIMEOUT}")
    endif()
    math(EXPR _ctest_timeout "2 * ${_run_timeout} + 600")

    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMODE=${MODE}"
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/Terrain_Stress_Ridge.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DPLTFILE=${PLTFILE}"
        "-DOPTIONS=${ADD_TEST_TSR_OPTIONS}"
        "-DCONTROL_OPTIONS=${ADD_TEST_TSR_CONTROL_OPTIONS}"
        "-DWMAX=${ADD_TEST_TSR_WMAX}"
        "-DRUN_TIMEOUT=${_run_timeout}"
        "-DON_OPTIONS=${ADD_TEST_TSR_ON_OPTIONS}"
        "-DOFF_OPTIONS=${ADD_TEST_TSR_OFF_OPTIONS}"
        "-DRTOL=${ADD_TEST_TSR_RTOL}"
        "-DATOL=${ADD_TEST_TSR_ATOL}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTerrainStressRidge.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT ${_ctest_timeout}
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/survive/simulation.log;${CURRENT_TEST_BINARY_DIR}/control/simulation.log;${CURRENT_TEST_BINARY_DIR}/option_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/option_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/agree.log")
endfunction(add_test_terrain_stress_ridge)

# The numeric log comparison add_test_box_parity's DATALOG relies on: a comparator that
# accepts everything passes every test that uses it, so it needs its own test.  Pure CMake,
# no ERF run, hence the "unit" label.
add_test(CompareDataLogs_SelfTest ${CMAKE_COMMAND}
    "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/test_files/CompareDataLogs_SelfTest"
    -P ${PROJECT_SOURCE_DIR}/Tests/CompareDataLogsSelfTest.cmake)
set_tests_properties(CompareDataLogs_SelfTest
    PROPERTIES
    TIMEOUT 60
    PROCESSORS 1
    LABELS "unit;box-parity")

# The wildcard expansion the same scripts rely on to find erf_exec and fcompare in a
# multi-config build tree.  A resolution that picks the wrong binary, or none at all, only
# shows up on Windows, and there as a regression test that fails before it starts, so it is
# tested here on every platform.  Pure CMake, no ERF run, hence the "unit" label.
add_test(ResolveExecutable_SelfTest ${CMAKE_COMMAND}
    "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/test_files/ResolveExecutable_SelfTest"
    -P ${PROJECT_SOURCE_DIR}/Tests/ResolveExecutableSelfTest.cmake)
set_tests_properties(ResolveExecutable_SelfTest
    PROPERTIES
    TIMEOUT 60
    PROCESSORS 1
    LABELS "unit")

# The nightly case Exec/RegTests/NoahMP_Ideal keeps a copy of Noah-MP's parameter table so it
# runs in place; fail as soon as that copy stops matching the submodule, so the nightly
# reference never silently tests stale parameters. A file comparison: no Noah-MP build needed.
# Registered only when the submodule is checked out, which every CI job does.
set(ERF_NOAHMP_TABLE "${PROJECT_SOURCE_DIR}/Submodules/Noah-MP/parameters/NoahmpTable.TBL")
if(EXISTS "${ERF_NOAHMP_TABLE}")
  add_test(NoahMP_Ideal_TableMatchesSubmodule ${CMAKE_COMMAND}
      "-DSUBMODULE_TABLE=${ERF_NOAHMP_TABLE}"
      "-DCOPY_TABLE=${PROJECT_SOURCE_DIR}/Exec/RegTests/NoahMP_Ideal/NoahmpTable.TBL"
      -P ${PROJECT_SOURCE_DIR}/Tests/CheckNoahmpTableCopy.cmake)
  set_tests_properties(NoahMP_Ideal_TableMatchesSubmodule
      PROPERTIES
      TIMEOUT 60
      PROCESSORS 1
      LABELS "unit;noahmp")

  # The two-stream balance's copies of Noah-MP's soil and vegetation parameters
  # (erf.radiation.seb_soil_type, seb_vegetation_type) against the same table. Plain Python, no ERF run: every build with the submodule has it.
  if(ERF_TEST_PYTHON)
    add_test(NAME NoahMPSoilTable_MatchesSubmodule
        COMMAND ${ERF_TEST_PYTHON} ${PROJECT_SOURCE_DIR}/Tests/check_noahmp_soil_table.py
                --table ${ERF_NOAHMP_TABLE}
                --header ${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel/ForceRestore/ERF_NoahMPSoilTable.H
                --vegetation-header ${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel/ForceRestore/ERF_NoahMPVegetationTable.H)
    set_tests_properties(NoahMPSoilTable_MatchesSubmodule
        PROPERTIES
        TIMEOUT 60
        PROCESSORS 1
        LABELS "unit;radiation")
  endif()
endif()

# The static inputs checker (Exec/Tools/check_erf_inputs.py). Plain Python, no ERF
# run: its self-test writes small decks that must trip each check and siblings that
# must not, so a check that stops firing fails the test.
if(ERF_TEST_PYTHON)
  add_test(NAME InputsChecker_SelfTest
      COMMAND ${ERF_TEST_PYTHON} ${PROJECT_SOURCE_DIR}/Exec/Tools/check_erf_inputs.py --self-test)
  set_tests_properties(InputsChecker_SelfTest
      PROPERTIES
      TIMEOUT 120
      PROCESSORS 1
      LABELS "unit")
  # The inputs-file generator (Exec/Tools/erfcreateinput.py). Plain Python, no ERF run: it writes
  # a matrix of cases and checks every key against Source/, each deck with the checker above,
  # each dummy file against its reader's layout, and that refused combinations are refused.
  add_test(NAME InputsCreator_SelfTest
      COMMAND ${ERF_TEST_PYTHON} ${PROJECT_SOURCE_DIR}/Exec/Tools/erfcreateinput.py --self-test)
  set_tests_properties(InputsCreator_SelfTest
      PROPERTIES
      TIMEOUT 120
      PROCESSORS 1
      LABELS "unit")
  # The HRRR domain advisor (Exec/Tools/erfdomainadvisor.py). Plain Python, offline, no ERF
  # run: HRRR grid corners, the level chain and vertical grid against closed forms, the box
  # ERF builds from a met_em nest, the fire grid, the slope of a Gaussian hill, a PNG round
  # trip, and the written deck through the checker above.  Without numpy only the tests
  # that do not need it run.
  add_test(NAME DomainAdvisor_SelfTest
      COMMAND ${ERF_TEST_PYTHON} ${PROJECT_SOURCE_DIR}/Exec/Tools/erfdomainadvisor.py --self-test)
  set_tests_properties(DomainAdvisor_SelfTest
      PROPERTIES
      TIMEOUT 120
      PROCESSORS 1
      LABELS "unit")
  # The schema generator's unit tests (Exec/Tools/erf_inputs_schema): a synthetic source tree, git-archive mode
  # (needs git on PATH), the checker's --schema path.
  add_test(NAME InputsSchema_UnitTests
      COMMAND ${ERF_TEST_PYTHON} -m unittest discover -s ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_inputs_schema/tests)
  set_tests_properties(InputsSchema_UnitTests
      PROPERTIES
      TIMEOUT 300
      PROCESSORS 1
      LABELS "unit")
endif()

# Restart parity: run one deck straight, then to a checkpoint and on from it, and
# require the plotfile at the end to be identical (no gold file). Every run has a
# time limit; the default stays at 600, but an explicit RUN_TIMEOUT is forwarded
# unchanged to each leg and used to size the outer CTest watchdog.
# COMMON_OPTIONS reaches all three legs; RESTART_OPTIONS reaches the restart leg alone,
# which is where anything that changes the decomposition has to go.  ALLOW_DIFF_GRIDS
# lets fcompare compare plotfiles written on different BoxArrays, which a restart leg
# that re-makes the level-0 grids needs and no other restart test should want.
# CHK_NRANKS/RESTART_NRANKS give the checkpoint and restart legs separate rank counts, for
# the case of continuing a run on more ranks than it was written with; the straight leg
# follows the restart's count so the comparison isolates the restart, not the decomposition.
# REQUIRE_LEVEL0_REMAKE makes a regrid test fail if the restart stopped regridding, which
# would otherwise leave it silently comparing an ordinary restart and passing.
function(add_test_restart_parity TEST_NAME TEST_FILES_DIR STEP_CHK STEP_END)
    set(oneValueArgs "COMMON_OPTIONS" "RESTART_OPTIONS" "CHK_OPTIONS" "CHK_LEG_END" "CHK_NRANKS" "RESTART_NRANKS" "FCOMPARE_RTOL" "FCOMPARE_ATOL" "RUN_TIMEOUT" "DATALOG" "DATALOG_SIGDIGITS" "PLT2DFILE" "BNDRY_PLANES_DIR" "BNDRY_PLANES_FIRST_STEP" "BNDRY_PLANES_STEPS" "BNDRY_PLANES_READ_INPUT" "CHECKER" "CHECK_MODE" "CHECKER_LOG")
    cmake_parse_arguments(ADD_TEST_RP "ALLOW_DIFF_GRIDS;REQUIRE_LEVEL0_REMAKE;BNDRY_PLANES_STALE;BNDRY_PLANES_CUT_NEWLINE;BNDRY_PLANES_EARLY_STOP" "${oneValueArgs}" "" ${ARGN})
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_checker_log "")
    set(_post_checkpoint_log "")
    if(NOT "${ADD_TEST_RP_CHECK_MODE}" STREQUAL "")
        if("${ADD_TEST_RP_CHECKER}" STREQUAL "")
            message(FATAL_ERROR "${TEST_NAME}: CHECKER is required when CHECK_MODE is set")
        endif()
        if("${ADD_TEST_RP_CHECKER_LOG}" STREQUAL "")
            set(_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checkpoint-activity.log")
        else()
            set(_checker_log "${ADD_TEST_RP_CHECKER_LOG}")
        endif()
        if(ADD_TEST_RP_CHECK_MODE STREQUAL "wdm6_active")
            set(_post_checkpoint_log "${CURRENT_TEST_BINARY_DIR}/post_checkpoint_parity.log")
        endif()
    endif()

    set(_fcompare_rtol "${ERF_TEST_FCOMPARE_RTOL}")
    set(_fcompare_atol "${ERF_TEST_FCOMPARE_ATOL}")
    if(NOT "${ADD_TEST_RP_FCOMPARE_RTOL}" STREQUAL "")
        set(_fcompare_rtol "${ADD_TEST_RP_FCOMPARE_RTOL}")
    endif()
    if(NOT "${ADD_TEST_RP_FCOMPARE_ATOL}" STREQUAL "")
        set(_fcompare_atol "${ADD_TEST_RP_FCOMPARE_ATOL}")
    endif()
    set(_run_timeout 600)
    set(_ctest_timeout 600)
    if(DEFINED ADD_TEST_RP_RUN_TIMEOUT)
        set(_run_timeout "${ADD_TEST_RP_RUN_TIMEOUT}")
        math(EXPR _ctest_timeout "3 * ${_run_timeout} + 600")
    endif()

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
        "-DSTEP_CHK=${STEP_CHK}"
        "-DSTEP_END=${STEP_END}"
        "-DRTOL=${_fcompare_rtol}"
        "-DATOL=${_fcompare_atol}"
        "-DRUN_TIMEOUT=${_run_timeout}"
        "-DCOMMON_OPTIONS=${ADD_TEST_RP_COMMON_OPTIONS}"
        "-DRESTART_OPTIONS=${ADD_TEST_RP_RESTART_OPTIONS}"
        "-DALLOW_DIFF_GRIDS=${ADD_TEST_RP_ALLOW_DIFF_GRIDS}"
        "-DREQUIRE_LEVEL0_REMAKE=${ADD_TEST_RP_REQUIRE_LEVEL0_REMAKE}"
        "-DCHK_NRANKS=${ADD_TEST_RP_CHK_NRANKS}"
        "-DRESTART_NRANKS=${ADD_TEST_RP_RESTART_NRANKS}"
        "-DDATALOG=${ADD_TEST_RP_DATALOG}"
        "-DDATALOG_SIGDIGITS=${ADD_TEST_RP_DATALOG_SIGDIGITS}"
        "-DPLT2DFILE=${ADD_TEST_RP_PLT2DFILE}"
        "-DCHK_OPTIONS=${ADD_TEST_RP_CHK_OPTIONS}"
        "-DCHK_LEG_END=${ADD_TEST_RP_CHK_LEG_END}"
        "-DBNDRY_PLANES_DIR=${ADD_TEST_RP_BNDRY_PLANES_DIR}"
        "-DBNDRY_PLANES_FIRST_STEP=${ADD_TEST_RP_BNDRY_PLANES_FIRST_STEP}"
        "-DBNDRY_PLANES_STALE=${ADD_TEST_RP_BNDRY_PLANES_STALE}"
        "-DBNDRY_PLANES_STEPS=${ADD_TEST_RP_BNDRY_PLANES_STEPS}"
        "-DBNDRY_PLANES_CUT_NEWLINE=${ADD_TEST_RP_BNDRY_PLANES_CUT_NEWLINE}"
        "-DBNDRY_PLANES_EARLY_STOP=${ADD_TEST_RP_BNDRY_PLANES_EARLY_STOP}"
        "-DBNDRY_PLANES_READ_INPUT=${ADD_TEST_RP_BNDRY_PLANES_READ_INPUT}"
        "-DCHECKER=${ADD_TEST_RP_CHECKER}"
        "-DCHECK_MODE=${ADD_TEST_RP_CHECK_MODE}"
        "-DCHECKER_LOG=${_checker_log}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunRestartParity.cmake)
    # The reservation has to cover the widest leg, which need not be NP.
    set(_procs "${NP}")
    foreach(_n "${ADD_TEST_RP_CHK_NRANKS}" "${ADD_TEST_RP_RESTART_NRANKS}")
        if(NOT "${_n}" STREQUAL "" AND _n GREATER _procs)
            set(_procs "${_n}")
        endif()
    endforeach()

    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT ${_ctest_timeout}
        PROCESSORS ${_procs}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;restart-parity"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/straight/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/checkpoint.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/parity.log;${_checker_log};${_post_checkpoint_log}")
endfunction(add_test_restart_parity)

# Tiling parity: run one deck with MFIter tiling on and off and require identical
# 3D and 2D plotfiles (no gold file). Catches kernels that loop over the valid box
# while indexing per-tile work arrays. VARYING_3D / VARYING_2D list fields (space
# separated) that must take more than one value in the untiled run, so the
# agreement is not between two copies of a constant.
function(add_test_tiling_parity TEST_NAME TEST_FILES_DIR PLTFILE PLT2DFILE)
    set(options )
    set(oneValueArgs "RUNTIME_OPTIONS" "VARYING_3D" "VARYING_2D" "TILED_SIZE")
    set(multiValueArgs )
    cmake_parse_arguments(ADD_TEST_TP "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DRUNTIME_OPTIONS=${ADD_TEST_TP_RUNTIME_OPTIONS}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DRTOL=${ERF_TEST_FCOMPARE_RTOL}"
        "-DATOL=${ERF_TEST_FCOMPARE_ATOL}"
        "-DPLTFILE=${PLTFILE}"
        "-DPLT2DFILE=${PLT2DFILE}"
        "-DVARYING_3D=${ADD_TEST_TP_VARYING_3D}"
        "-DVARYING_2D=${ADD_TEST_TP_VARYING_2D}"
        "-DTILED_SIZE=${ADD_TEST_TP_TILED_SIZE}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTilingParity.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/tiled.log;${CURRENT_TEST_BINARY_DIR}/untiled.log;${CURRENT_TEST_BINARY_DIR}/fcompare_plt.log;${CURRENT_TEST_BINARY_DIR}/fcompare_plt2d.log;${CURRENT_TEST_BINARY_DIR}/fextrema_plt.log;${CURRENT_TEST_BINARY_DIR}/fextrema_plt2d.log")
endfunction(add_test_tiling_parity)

function(add_test_cloud_chamber_budget TEST_NAME MODE SOURCE_NAME)
    set(_cloud_chamber_input_name "${SOURCE_NAME}")
    set(TEST_FILES_DIR "${SOURCE_NAME}")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${_cloud_chamber_input_name}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        "-DMODE=${MODE}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberBudget.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log;${CURRENT_TEST_BINARY_DIR}/cloud_chamber_budget.dat")
endfunction(add_test_cloud_chamber_budget)

# Compare sidewall panels against scalar-wall controls using the fluxes retained
# by the solver. Each MPI rank owns a different slab of the same two wet walls.
function(add_test_cloud_chamber_sidewall_bands TEST_NAME)
    if(NOT ERF_ENABLE_MPI OR ERF_TEST_NRANKS LESS 2)
        return() # This regression checks a vertical split across MPI ranks.
    endif()
    find_program(ERF_TEST_AWK NAMES awk gawk mawk)
    if(NOT ERF_TEST_AWK)
        message(STATUS "Skipping ${TEST_NAME}: no awk for the floating-point budget check")
        return()
    endif()
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DAWK=${ERF_TEST_AWK}"
        "-DMPI_HELPER=${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake"
        -P "${CURRENT_TEST_BINARY_DIR}/RunSidewallBands.cmake")
    set(logs "")
    foreach(leg IN ITEMS cold hot one_band panels)
        list(APPEND logs "${CURRENT_TEST_BINARY_DIR}/${leg}/simulation.log"
                         "${CURRENT_TEST_BINARY_DIR}/${leg}/cloud_chamber_budget.dat")
    endforeach()
    list(APPEND logs "${CURRENT_TEST_BINARY_DIR}/most_zlo/simulation.log"
                     "${CURRENT_TEST_BINARY_DIR}/most_xlo/simulation.log")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
        LABELS "regression;cloud-chamber" ENVIRONMENT "OMP_NUM_THREADS=1;LC_ALL=C"
        ATTACHED_FILES_ON_FAIL "${logs}")
endfunction()

# At-rest test: a hydrostatic atmosphere over terrain must stay at rest with lateral
# outflow boundaries, where the mesh is extrapolated past the domain and the base state in
# the ghost cells has to be built at the height the mesh puts them at rather than copied.
# An optional fifth argument, FACES, is "x" (the default) or "xy": which lateral boundaries the
# runner sets to symmetry and to outflow.
function(add_test_at_rest_terrain_outflow TEST_NAME PLTFILE TOLERANCE GRADP_TOLERANCE)
    set(FACES "x")
    if(ARGC GREATER 4)
        set(FACES "${ARGV4}")
    endif()
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DPLTFILE=${PLTFILE}"
        "-DTOLERANCE=${TOLERANCE}"
        "-DGRADP_TOLERANCE=${GRADP_TOLERANCE}"
        "-DFACES=${FACES}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunAtRestTerrainOutflow.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/symmetry/simulation.log;${CURRENT_TEST_BINARY_DIR}/outflow/simulation.log;${CURRENT_TEST_BINARY_DIR}/at_rest.log")
endfunction(add_test_at_rest_terrain_outflow)

# Field-bounds test: run one deck and require the extrema of a plotfile variable to stay
# within [LO, HI]. The three inflow cases keep a 300 K box at 300 K: a primitive theta from
# a dirichlet_file is multiplied by the ghost density the face prescribes on an Inflow face
# (InflowThetaDensity) and on an inflow_outflow face (InflowOutflowThetaFile), and only the
# face that read the file uses it (InflowThetaFileOtherFace, a second inflow face with its
# own density and theta).  PRE_INPUT names a deck in the test folder to run first, in the same
# folder (BndryPlanes_MoistTemperature writes the boundary planes its deck then reads).  MIN_HI
# and MAX_LO further require the minimum to be at most MIN_HI and the maximum at least MAX_LO.
# INPUT names the deck when it is not <TEST_NAME>.i (set TEST_FILES_DIR before the call when
# the deck lives in another test's directory).
function(add_test_field_bounds TEST_NAME PLTFILE VARIABLE LO HI)
    cmake_parse_arguments(ADD_TEST_FB "" "PRE_INPUT;MIN_HI;MAX_LO;INPUT" "" ${ARGN})
    set(_input "${TEST_NAME}.i")
    if(NOT "${ADD_TEST_FB_INPUT}" STREQUAL "")
        set(_input "${ADD_TEST_FB_INPUT}")
    endif()
    setup_test()
    set(_pre_input "")
    if(NOT "${ADD_TEST_FB_PRE_INPUT}" STREQUAL "")
        set(_pre_input "${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_FB_PRE_INPUT}")
    endif()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DPLTFILE=${PLTFILE}"
        "-DVARIABLE=${VARIABLE}"
        "-DLO=${LO}"
        "-DHI=${HI}"
        "-DPRE_INPUT=${_pre_input}"
        "-DMIN_HI=${ADD_TEST_FB_MIN_HI}"
        "-DMAX_LO=${ADD_TEST_FB_MAX_LO}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunFieldBounds.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/simulation.log")
endfunction(add_test_field_bounds)

# Run test_files/<TEST_NAME>/<TEST_NAME>.i and require every cell at or above Z_MIN in the
# vertical column through the domain center of PLTFILE to lie within [LO, HI] for each
# variable (Tests/RunColumnBounds.cmake). VARIABLES, LOS and HIS are comma-separated lists.
# Optional keywords: Z_MAX also skips the cells above it; N_CELLS is the number of cells the
# check must cover; OPTIONS is a space-separated list of inputs appended to the command line;
# INPUT names the deck when it is not <TEST_NAME>.i (set TEST_FILES_DIR before the call when
# the deck lives in another test's directory).
function(add_test_column_bounds TEST_NAME PLTFILE Z_MIN VARIABLES LOS HIS)
    cmake_parse_arguments(ADD_TEST_CB "" "Z_MAX;N_CELLS;OPTIONS;INPUT" "" ${ARGN})
    if(ADD_TEST_CB_UNPARSED_ARGUMENTS OR ADD_TEST_CB_KEYWORDS_MISSING_VALUES)
        message(FATAL_ERROR "add_test_column_bounds(${TEST_NAME}): unknown argument or keyword "
                "without a value: ${ADD_TEST_CB_UNPARSED_ARGUMENTS} ${ADD_TEST_CB_KEYWORDS_MISSING_VALUES}")
    endif()
    set(_input "${TEST_NAME}.i")
    if(NOT "${ADD_TEST_CB_INPUT}" STREQUAL "")
        set(_input "${ADD_TEST_CB_INPUT}")
    endif()
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DPLTFILE=${PLTFILE}"
        "-DZ_MIN=${Z_MIN}"
        "-DZ_MAX=${ADD_TEST_CB_Z_MAX}"
        "-DN_CELLS=${ADD_TEST_CB_N_CELLS}"
        "-DOPTIONS=${ADD_TEST_CB_OPTIONS}"
        "-DVARIABLES=${VARIABLES}"
        "-DLOS=${LOS}"
        "-DHIS=${HIS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunColumnBounds.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/simulation.log")
endfunction(add_test_column_bounds)

# Positive startup regression for the retained legacy theta/qv parser path.
# This intentionally has no physical-temperature or physical-wall keys.
function(add_test_cloud_chamber_legacy_config TEST_NAME)
    set(TEST_FILES_DIR "CloudChamber_Legacy_Config")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_input "${CURRENT_TEST_BINARY_DIR}/CloudChamber_Legacy_Config.i")
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(output_directory "${CURRENT_TEST_BINARY_DIR}/legacy_plt00000")
    set(output_artifact "${output_directory}/Header")
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLOG=${test_log}"
        "-DOUTPUT_DIRECTORY=${output_directory}"
        "-DOUTPUT_ARTIFACT=${output_artifact}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberConfigSuccess.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 180
        PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;configuration"
        ATTACHED_FILES_ON_FAIL "${test_log};${output_artifact}")
endfunction(add_test_cloud_chamber_legacy_config)
# Negative startup tests for the Native SHOC transport modes removed from the
# production input contract.  The shared fixture supplies a complete Native
# SHOC run, while the runtime option exercises the real ParmParse reader path.
function(add_test_shoc_removed_transport TEST_NAME RUNTIME_OPTION EXPECTED_MESSAGE
        EXPECTED_GUIDANCE_1 EXPECTED_GUIDANCE_2)
    set(TEST_FILES_DIR "SHOC_Stable_Clear")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_input "${CURRENT_TEST_BINARY_DIR}/SHOC_Stable_Clear.i")
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DRUNTIME_OPTIONS=${RUNTIME_OPTION}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLOG=${test_log}"
        "-DEXPECTED_MESSAGE=${EXPECTED_MESSAGE}"
        "-DEXPECTED_GUIDANCE_1=${EXPECTED_GUIDANCE_1}"
        "-DEXPECTED_GUIDANCE_2=${EXPECTED_GUIDANCE_2}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunShocRemovedTransportConfig.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 180
        PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;shoc;configuration"
        ATTACHED_FILES_ON_FAIL "${test_log}")
endfunction(add_test_shoc_removed_transport)

add_test_shoc_removed_transport(SHOC_Removed_Scalar_Host_Diffusion
    "erf.shoc.transport_mode=host_diffusion"
    "erf.shoc.transport_mode = host_diffusion has been removed for native SHOC"
    "Use erf.shoc.transport_mode = state_update"
    "")
add_test_shoc_removed_transport(SHOC_Removed_Momentum_Host_Diffusion
    "erf.shoc.momentum_transport=host_diffusion"
    "erf.shoc.momentum_transport = host_diffusion has been removed for native SHOC"
    "state_update"
    "none")

# The EAMxx SHOC has been removed: selecting it, or setting one of its two options, stops at
# startup with a pointer to native SHOC
add_test_shoc_removed_transport(SHOC_Removed_EAMxx_PBLType
    "erf.pbl_type=EAMXX_SHOC"
    "erf.pbl_type = EAMXX_SHOC is no longer available"
    "use erf.pbl_type = NATIVE_SHOC"
    "")
add_test_shoc_removed_transport(SHOC_Removed_EAMxx_ApplyTms
    "erf.shoc.apply_tms=true"
    "erf.shoc.apply_tms is no longer accepted"
    "native SHOC does not use it"
    "")
add_test_shoc_removed_transport(SHOC_Removed_EAMxx_CheckFluxState
    "erf.shoc.check_flux_state=true"
    "erf.shoc.check_flux_state is no longer accepted"
    "native SHOC does not use it"
    "")

# erf.pbl_type = SHOC used to select the EAMxx SHOC and now selects native SHOC: the two names
# must give the same answer
add_test_option_parity(SHOC_LegacyName_Is_NativeShoc SHOC_Stable_Clear "plt00010"
    COMMON_OPTIONS "erf.input_sounding_file=../input_sounding_stable_clear max_step=10"
    OFF_OPTIONS "erf.pbl_type=NATIVE_SHOC"
    ON_OPTIONS  "erf.pbl_type=SHOC")
set_property(TEST SHOC_LegacyName_Is_NativeShoc APPEND PROPERTY LABELS "shoc")

# Production wiring regression: two dry runs differ only in xlo roughness;
# the checker requires finite output and a resolvable z0_m response.

function(add_test_cloud_chamber_neutral_momentum TEST_NAME)
    set(TEST_FILES_DIR "CloudChamber_Dry_NeutralMomentum")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/CloudChamber_Dry_NeutralMomentum.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberNeutralMomentum.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;neutral-roughness"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/z0_baseline/simulation.log;${CURRENT_TEST_BINARY_DIR}/z0_changed/simulation.log;${CURRENT_TEST_BINARY_DIR}/neutral_momentum_checker.log")
endfunction(add_test_cloud_chamber_neutral_momentum)

# Production wiring regression for fixed bulk aerodynamic momentum.  The
# harness changes only C_D and requires a measurable velocity response.
function(add_test_cloud_chamber_fixed_momentum TEST_NAME)
    set(TEST_FILES_DIR "CloudChamber_Dry_FixedMomentum")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/CloudChamber_Dry_FixedMomentum.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberFixedMomentum.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;bulk-momentum"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/cd_baseline/simulation.log;${CURRENT_TEST_BINARY_DIR}/cd_changed/simulation.log;${CURRENT_TEST_BINARY_DIR}/fixed_momentum_checker.log")
endfunction(add_test_cloud_chamber_fixed_momentum)

# Production wiring regression for all-channel horizontal MOST.  The harness
# checks wet-wall budgets in both runs and changes only horizontal momentum
# transfer to require an observable production-path momentum response.
function(add_test_cloud_chamber_most TEST_NAME)
    set(TEST_FILES_DIR "CloudChamber_SatAdj_MOSTMixedWalls")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/CloudChamber_SatAdj_MOSTMixedWalls.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberMOST.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;most"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/most_baseline/simulation.log;${CURRENT_TEST_BINARY_DIR}/most_changed/simulation.log;${CURRENT_TEST_BINARY_DIR}/most_momentum_checker.log")
endfunction(add_test_cloud_chamber_most)

function(add_test_cloud_chamber_fixed_dt_guard TEST_NAME)
    set(test_log "${CMAKE_CURRENT_BINARY_DIR}/${TEST_NAME}.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DTEST_EXE=$<TARGET_FILE:erf_cloud_chamber_wall_dt_guard_check>"
        "-DLOG=${test_log}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberWallDtGuardFailure.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 120
        PROCESSORS 1
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;configuration"
        ATTACHED_FILES_ON_FAIL "${test_log}")
endfunction(add_test_cloud_chamber_fixed_dt_guard)

function(add_test_cloud_chamber_openmp TEST_NAME)
    set(TEST_FILES_DIR "CloudChamber_SatAdj")
    if (ARGC GREATER 1)
        set(TEST_FILES_DIR "${ARGV1}")
    endif()
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DCHECKER=${CLOUD_CHAMBER_CHECKER}"
        "-DCMAKE_COMMAND=${CMAKE_COMMAND}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunCloudChamberOpenMP.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;cloud-chamber;openmp"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/omp_1_thread/simulation.log;${CURRENT_TEST_BINARY_DIR}/omp_2_threads/simulation.log;${CURRENT_TEST_BINARY_DIR}/openmp_parity.log")
endfunction(add_test_cloud_chamber_openmp)

# Native SHOC regression test.  This intentionally remains separate from
# add_test_r so existing registrations retain their exact command and
# fixture behavior.  TEST_FILES_DIR and INPUT_FILE allow the small SHOC
# matrix to reuse a physical fixture while keeping unique binary and gold
# directories.  The checker runs before the selected gold comparison path.
function(add_test_shoc_r TEST_NAME TEST_DIR TEST_EXE PLTFILE)
    set(options SKIP_GOLD)
    set(oneValueArgs "TEST_FILES_DIR" "INPUT_FILE" "CHECK_MODE" "RUNTIME_OPTIONS" "TIMEOUT"
        "GOLD_COMPARISON" "GOLD_MODE")
    set(multiValueArgs "LABELS")
    cmake_parse_arguments(ADD_TEST_SHOC_R "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    set(TEST_FILES_DIR "${ADD_TEST_SHOC_R_TEST_FILES_DIR}")
    setup_test()

    if("${ADD_TEST_SHOC_R_INPUT_FILE}" STREQUAL "")
        set(test_input "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i")
    else()
        set(test_input "${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_SHOC_R_INPUT_FILE}")
    endif()

    set(RUNTIME_OPTIONS "${ADD_TEST_SHOC_R_RUNTIME_OPTIONS}")
    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    if(ADD_TEST_SHOC_R_GOLD_COMPARISON)
        set(_shoc_gold_comparison "${ADD_TEST_SHOC_R_GOLD_COMPARISON}")
    else()
        set(_shoc_gold_comparison "fcompare")
    endif()
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DINPUT=${test_input}"
        "-DRUNTIME_OPTIONS=${RUNTIME_OPTIONS}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLOG=${test_log}"
        "-DCHECKER=${SHOC_PLOTFILE_CHECKER}"
        "-DCHECK_MODE=${ADD_TEST_SHOC_R_CHECK_MODE}"
        "-DINITIAL=${CURRENT_TEST_BINARY_DIR}/plt00000"
        "-DMIDPOINT=${CURRENT_TEST_BINARY_DIR}/plt00010"
        "-DFINAL=${CURRENT_TEST_BINARY_DIR}/${PLTFILE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DGOLD_DIFFERENTIAL=${SHOC_GOLD_DIFFERENTIAL}"
        "-DGOLD_COMPARISON=${_shoc_gold_comparison}"
        "-DGOLD_MODE=${ADD_TEST_SHOC_R_GOLD_MODE}"
        "-DRTOL=${ERF_TEST_FCOMPARE_RTOL}"
        "-DATOL=${ERF_TEST_FCOMPARE_ATOL}"
        "-DGOLD=${PLOT_GOLD}"
        "-DSKIP_GOLD=${ADD_TEST_SHOC_R_SKIP_GOLD}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunShocRegression.cmake)
    if(DEFINED ADD_TEST_SHOC_R_TIMEOUT)
        set(_shoc_timeout "${ADD_TEST_SHOC_R_TIMEOUT}")
    else()
        set(_shoc_timeout 600)
    endif()
    if(ADD_TEST_SHOC_R_LABELS)
        set(_shoc_labels "${ADD_TEST_SHOC_R_LABELS}")
    else()
        set(_shoc_labels "regression;shoc")
    endif()
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT ${_shoc_timeout}
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "${_shoc_labels}"
        ATTACHED_FILES_ON_FAIL "${test_log}")
endfunction(add_test_shoc_r)

function(add_test_shoc_mutation TEST_NAME MUTATION_OPTION TARGET_FIELD
        MIN_FINAL_DIFFERENCE MIN_BASELINE_EVOLUTION MAX_MUTANT_TO_BASELINE_EVOLUTION_RATIO)
    set(TEST_FILES_DIR "SHOC_Stable_Clear")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_baseline_dir "${CURRENT_TEST_BINARY_DIR}/baseline")
    set(_mutant_dir "${CURRENT_TEST_BINARY_DIR}/mutant")
    file(MAKE_DIRECTORY "${_baseline_dir}" "${_mutant_dir}")
    file(COPY "${CURRENT_TEST_SOURCE_DIR}/." DESTINATION "${_baseline_dir}")
    file(COPY "${CURRENT_TEST_SOURCE_DIR}/." DESTINATION "${_mutant_dir}")

    set(_baseline_log "${_baseline_dir}/${TEST_NAME}_baseline.log")
    set(_mutant_log "${_mutant_dir}/${TEST_NAME}_mutant.log")
    add_test(${TEST_NAME} ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DBASELINE_INPUT=${_baseline_dir}/SHOC_Stable_Clear.i"
        "-DMUTANT_INPUT=${_mutant_dir}/SHOC_Stable_Clear.i"
        "-DBASELINE_OPTIONS="
        "-DMUTANT_OPTIONS=${MUTATION_OPTION}"
        "-DBASELINE_WORKING_DIRECTORY=${_baseline_dir}"
        "-DMUTANT_WORKING_DIRECTORY=${_mutant_dir}"
        "-DBASELINE_LOG=${_baseline_log}"
        "-DMUTANT_LOG=${_mutant_log}"
        "-DCHECKER=${SHOC_MUTATION_DIFFERENTIAL}"
        "-DTARGET_FIELD=${TARGET_FIELD}"
        "-DMIN_FINAL_DIFFERENCE=${MIN_FINAL_DIFFERENCE}"
        "-DMIN_BASELINE_EVOLUTION=${MIN_BASELINE_EVOLUTION}"
        "-DMAX_MUTANT_TO_BASELINE_EVOLUTION_RATIO=${MAX_MUTANT_TO_BASELINE_EVOLUTION_RATIO}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunShocMutationRegression.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;shoc;mutation"
        ATTACHED_FILES_ON_FAIL "${_baseline_log};${_mutant_log}")
endfunction(add_test_shoc_mutation)

# Negative-control regression: the true fixed_dt > dt_wall guard must fire
# and expose stable diagnostic fields for automated CI forensics.
add_test_cloud_chamber_fixed_dt_guard(CloudChamber_Bulk_FixedDtGuard)

if(ERF_ENABLE_MPI)
add_test_anelastic_wall_diffusion(AnelasticWallDiffusion_X 0)
add_test_anelastic_wall_diffusion(AnelasticWallDiffusion_Y 1)
add_test_anelastic_wall_diffusion(AnelasticWallDiffusion_Z 2)
# Same stationary state as the _X case, but with erf.timestepping_type = MidPoint so the
# vertical implicit diffusion stays on (the _X/_Y/_Z cases opt out with vert_implicit).
add_test_anelastic_wall_diffusion(AnelasticWallDiffusion_X_MidPoint 0)
add_test_cloud_chamber(CloudChamber_Dry dry)
add_test_cloud_chamber_legacy_config(CloudChamber_Legacy_Config)
add_test_cloud_chamber_neutral_momentum(CloudChamber_Dry_NeutralMomentumActivation)
add_test_cloud_chamber_fixed_momentum(CloudChamber_Dry_FixedMomentumActivation)
add_test_cloud_chamber(CloudChamber_SatAdj cloudy)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_Kessler_NoRain Kessler_NoRain)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_Kessler Kessler)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_SAM_NoPrecip_NoIce SAM_NoPrecip_NoIce)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_SAM_NoIce SAM_NoIce)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_SAM SAM)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_WSM6 WSM6)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_WDM6 WDM6)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_Morrison_NoIce Morrison_NoIce)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_Morrison Morrison)
add_test_cloud_chamber_bulk_model(CloudChamber_BulkSmoke_MoistNoCondensation MoistNoCondensation)
if(ERF_PRECISION STREQUAL "DOUBLE")
add_test_cloud_chamber_active_condensation(CloudChamber_Active_KesslerNoRain)
endif()
add_test_cloud_chamber_bulk_legacy(CloudChamber_BulkSmoke_Legacy_Kessler_NoRain Kessler_NoRain)
# These runs exercise initialization rejection through global solver guards or
# the Cloud Chamber typed allowlist. Direct parser failures have separate tests.
add_test_cloud_chamber_bulk_reject(CloudChamber_GlobalReject_SBM SBM 0
    "SBM does not support molecular diffusion")
# Motivation: Cloud Chamber accepts SDM, but without particle support the
# global build-capability guard must still reject it before time stepping.
if(NOT ERF_ENABLE_PARTICLES)
    add_test_cloud_chamber_bulk_reject(CloudChamber_GlobalReject_SuperDroplets SuperDroplets 0
        "Lagrangian microphysics can be used when compiled with ERF_USE_PARTICLES")
endif()
add_test_cloud_chamber_bulk_reject(CloudChamber_GlobalReject_Budget Kessler 1
    "cloud_chamber_budget_interval supports only physical_temperature_rh")
add_test_cloud_chamber_parser_reject(CloudChamber_ParserReject_SBM SBM)
add_test_cloud_chamber_parser_reject(CloudChamber_ParserReject_None None
    EXPECTED_TEXT "omit erf.moisture_model for dry mode")
add_test_cloud_chamber_parity(CloudChamber_SatAdj_Parity)
add_test_cloud_chamber_budget(CloudChamber_SatAdj_AllDry all_dry CloudChamber_SatAdj_AllDry)
add_test_cloud_chamber_budget(CloudChamber_SatAdj_WetBudget wet_budget CloudChamber_SatAdj_WetBudget)
add_test_cloud_chamber_sidewall_bands(CloudChamber_SidewallBands)
add_test_cloud_chamber_budget(CloudChamber_SatAdj_BulkMixedWet bulk_wet CloudChamber_SatAdj_BulkMixedWet)
add_test_cloud_chamber_budget(CloudChamber_SatAdj_NeutralWetBudget neutral_wet CloudChamber_SatAdj_NeutralWet)
add_test_cloud_chamber_budget(CloudChamber_SatAdj_MOSTWetBudget most_wet CloudChamber_SatAdj_MOSTWetBudget)
add_test_cloud_chamber_most(CloudChamber_SatAdj_MOSTMixedWalls)
if(ERF_ENABLE_OPENMP)
add_test_cloud_chamber_openmp(CloudChamber_SatAdj_OpenMP)
# Exercise both no-substepping integrators with cut cells, multiple boxes and
# multiple tiles per box, comparing one and two threads. MPI builds check the
# hybrid MPI/OpenMP path. The anelastic case needs its projection to converge
# to 1e-12, which single precision cannot reach.
set(eb_nosub_threads 2)
foreach(mode IN ITEMS Compressible Anelastic)
    if(mode STREQUAL "Anelastic" AND ERF_PRECISION STREQUAL "SINGLE")
        continue()
    endif()
    set(test_name "EB_NoSubstep_OpenMP_${mode}")
    set(test_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/${test_name}")
    file(MAKE_DIRECTORY "${test_dir}")
    if(ERF_ENABLE_MPI)
        set(nranks ${ERF_TEST_NRANKS})
    else()
        set(nranks 1)
    endif()
    math(EXPR processors "${eb_nosub_threads} * ${nranks}")
    resolve_test_exe("" "erf_exec" test_exe)
    if(mode STREQUAL "Anelastic")
        set(test_input "${PROJECT_SOURCE_DIR}/Exec/RegTests/WitchOfAgnesi/inputs_EB_anelastic")
        # The projection's reductions depend on the thread count; the runs
        # agree to about 1e-11 relative
        set(rtol 1.e-9)
        set(atol 1.e-9)
    else()
        set(test_input "${PROJECT_SOURCE_DIR}/Exec/RegTests/EB_Poiseuille/inputs_compressible")
        set(rtol ${ERF_TEST_FCOMPARE_RTOL})
        set(atol ${ERF_TEST_FCOMPARE_ATOL})
    endif()
    add_test(NAME ${test_name} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${nranks}"
        "-DTEST_EXE=${test_exe}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${test_input}"
        "-DWORKING_DIRECTORY=${test_dir}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DMODE=${mode}"
        "-DRTOL=${rtol}"
        "-DATOL=${atol}"
        "-DTHREADS=${eb_nosub_threads}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunEBNoSubstepOpenMP.cmake)
    set_tests_properties(${test_name} PROPERTIES
        TIMEOUT 360 PROCESSORS ${processors} LABELS "regression;eb;openmp"
        ATTACHED_FILES_ON_FAIL "${test_dir}/omp_1/simulation.log;${test_dir}/omp_${eb_nosub_threads}/simulation.log;${test_dir}/parity.log")
endforeach()
endif()
# ctest runs this argv directly, with no shell, so the launcher cannot be
# pasted in as one word: "flux run" has to reach ctest as two arguments.
erf_mpi_launcher_command(SHOC_DIFFERENTIAL_LAUNCHER
    LAUNCHER "${MPIEXEC_EXECUTABLE}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "SHOC microphysics differential test"
    OPTIONAL)
add_test(SHOC_Unstable_Cloud_SatAdj_vs_NoCond
    ${SHOC_DIFFERENTIAL_LAUNCHER}
    ${SHOC_MICROPHYSICS_DIFFERENTIAL}
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/SHOC_Unstable_Cloud_SatAdj_Property/plt00020
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/SHOC_Unstable_Cloud_NoCond_Property/plt00020)
set_tests_properties(SHOC_Unstable_Cloud_SatAdj_vs_NoCond
    PROPERTIES
    DEPENDS "SHOC_Unstable_Cloud_SatAdj_Property;SHOC_Unstable_Cloud_NoCond_Property"
    TIMEOUT 120
    PROCESSORS 1
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/"
    LABELS "regression;shoc;microphysics")
# execute_process needs mpiexec, and does not expand the executable globs used on Windows
if(NOT WIN32)
# A round hill with outflow (and then ho_outflow) on all four lateral faces, so that the corner
# ghost cells lie outside two faces at once, a stratified, moist base state (theta_0 and qv_0 vary with height, and qv
# enters the equation of state), and acoustic substepping: the conserved state outside an outflow
# face over sloping terrain is a perturbation from the base state the ghost cells hold at their
# own height
add_test_at_rest_terrain_outflow(AtRestTerrainOutflow "plt00200" 1.0e-8 0.1 "xy")
# The same atmosphere at rest with a refined level over the hill that stops at mid-height: the base
# state of the refined level in its ghost cells above its top, which the state there is a
# perturbation from, must be in discrete hydrostatic balance with the level's top cells.  Without
# that, max|w| reaches 4e-8 by step 200 (the coordinate surfaces keep the terrain's shape aloft)
add_test_field_bounds(AtRestTerrain2LevPartialDepth "plt00200" z_velocity -1.0e-10 1.0e-10)
# A dry atmosphere at rest on a flat mesh with two refined levels on the ground: level 1 reaches the
# slip walls in x, stops at mid-height, and is not the finest level, so its base state is the nested
# one (build_nested_base_state).  The fill of that base state's ghost cells outside the walls must
# stay inside the level's own boxes in z; it ran over the domain's whole height, past the top of the
# boxes, and wrote outside the base state's memory.
add_test_field_bounds(AtRestFlat3LevPartialDepth "plt00050" z_velocity -1.0e-10 1.0e-10)
# Two-way coupling with a prognostic (rho KE) on the finer level only (Deardorff over Smagorinsky2D):
# the reflux must not add to (rho KE) of the coarse level, whose closure never advects or dissipates
# it.  With that reflux the coarse cells downwind of the refined level collected KE that its ghost
# cells took back in, and the maximum, 0.1 at the start, passed 0.99 by step 200.
add_test_field_bounds(TwoWay_KE_OneLevelClosure "plt00200" rhoKE -1.0e-12 0.2)
# The reverse, Smagorinsky2D over Deardorff: the finer level's (rho KE), which nothing evolves, must not
# be averaged down onto the coarse level, nor the coarse level's own flux be refluxed.  The uniform
# KE of the coarse level must decay as it does alone, to 0.0693; it grew to 0.76.
add_test_field_bounds(TwoWay_KE_CoarseClosure "plt00200" rhoKE -1.0e-12 0.0694 MAX_LO 0.0692)
# Both levels carry (rho KE), but only the finer one advects it (erf.advect_tke): no reflux either.
# With it the run stopped with a floating-point exception before step 50.
add_test_field_bounds(TwoWay_KE_AdvectOneLevel "plt00200" rhoKE -1.0e-12 2.0)
# Implicit Rayleigh damping of w, the default on an anelastic level: anelastic flow over the Schar
# mountain with Rayleigh damping of w at rayleigh_dampcoef * dt = 3.  Damped implicitly, w stays at
# the mountain-wave value (max |w| 1.68 m/s); with erf.rayleigh_damping_type = SlowExplicit it
# blows up (floating-point exception by step 60).
add_test_field_bounds(AnelasticRayleighSlowImplicit "plt00060" z_velocity -3.0 3.0)
# SlowImplicit is for levels without acoustic substeps; one with them is refused
add_test_abort(AnelasticRayleighSlowImplicit_SubstepAbort
    ${CMAKE_CURRENT_SOURCE_DIR}/test_files/AnelasticRayleighSlowImplicit AnelasticRayleighSlowImplicit.i
    "SlowImplicit needs a level without acoustic"
    "erf.rayleigh_damping_type=SlowImplicit erf.compressibility_type=FullyCompressible erf.fixed_fast_dt=0.5")
add_test_field_bounds(InflowThetaDensity "plt00010" theta 299.999 300.001)
add_test_field_bounds(InflowOutflowThetaFile "plt00010" theta 299.999 300.001)
add_test_field_bounds(InflowThetaFileOtherFace "plt00010" theta 299.999 300.001)
# Anelastic inflow faces give theta without <face>.density: it is made conserved with the
# base-state density at each height of a stratified column, on an Inflow face, on an
# inflow_outflow face, and from a dirichlet_file on an inflow_outflow face (#5256)
add_test_field_bounds(AnelasticInflowStratified "plt00100" theta 300.99 301.01)
add_test_field_bounds(AnelasticInflowOutflowStratified "plt00100" theta 300.99 301.01)
add_test_field_bounds(AnelasticInflowOutflowThetaFile "plt00100" theta 300.99 301.01)
# A face that gives a scalar but no theta takes theta from the interior, and the scalar it
# gives fills the domain
add_test_field_bounds(AnelasticInflowScalarOnly "plt00100" theta 299.99 300.01)
set(TEST_FILES_DIR "AnelasticInflowScalarOnly")
add_test_field_bounds(AnelasticInflowScalarOnly_Scalar "plt00100" scalar 1.99 2.01
                      INPUT AnelasticInflowScalarOnly.i)
unset(TEST_FILES_DIR)
# ... and stop on a <face>.density, on scalar planes read without density planes, and on an
# inflow_outflow z face, which the vertical fills do not handle
set(_anel_inflow_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/AnelasticInflowStratified)
add_test_abort(AnelasticInflow_FaceDensity ${_anel_inflow_dir} AnelasticInflowStratified.i
               "xlo.density must be omitted in anelastic" "xlo.density=1.0")
add_test_abort(AnelasticInflow_PlanesWithoutDensity ${_anel_inflow_dir} AnelasticInflowStratified.i
               "but not density in an anelastic run"
               "erf.input_bndry_planes=1 erf.bndry_file=NoSuchPlanes 'erf.bndry_input_var_names=velocity theta'")
add_test_abort(InflowOutflow_ZFace ${_anel_inflow_dir} AnelasticInflowStratified.i
               "inflow_outflow is supported on x and y faces only"
               "zhi.type=inflow_outflow 'zhi.velocity=0 0 0'")
# Where the flow leaves through an inflow_outflow face its ghost cells are foextrap (#5136);
# left unfilled, they held bogus_large_value after a restart, so a restarted run differed
add_test_restart_parity(InflowOutflow_OutflowFaceRestart InflowOutflowOutflowFace 15 30)

# Boundary planes from a moist run: the temperature planes hold the moist temperature, and the
# reader converts them back to theta with the qv planes.  A uniform moist state (theta 300 K,
# qv 5 g/kg) writes the planes and reads them back at the faces of a subdomain, so theta must stay
# 300 K; without qv in the conversion it reached 300.086 K (erf-model/ERF#4290).  The
# BndryPlanes_MoistTemperature_*WithoutQv tests below read and write them without qv.
add_test_field_bounds(BndryPlanes_MoistTemperature "plt00050" theta 299.999 300.001
                      PRE_INPUT "BndryPlanes_MoistTemperature_Write.i")
set_tests_properties(BndryPlanes_MoistTemperature PROPERTIES FIXTURES_SETUP BndryPlanesMoist)
# Input sponge with a refined patch that does not reach the domain top: ran outside the patch's boxes at start-up
add_test_field_bounds(InputSponge_FinePatch "plt00004" x_velocity 5.9 8.5)
# The same patch made by a regrid at t = 2 instead of at start-up: the new level had no sponge
# profiles, and its first advance read an empty vector (erf-model/ERF#5143).  By step 8 the
# start-up adjustment reaches 8.61 m/s, so the upper bound is looser than InputSponge_FinePatch's
add_test_field_bounds(InputSponge_NewLevel "plt00008" x_velocity 5.9 9.0)
# Custom rhotheta, moisture and subsidence forcing (a cut-down Bomex) on a level that a regrid
# makes at t = 0.9 and remakes on larger grids at t = 2.1: the forcing was built only at
# start-up, so the new level had null sources and the remade level kept them on its old grids
# (erf-model/ERF#5151).  advance_dycore aborts if the forcing is not on the level's grids
add_test_field_bounds(CustomForcing_RegridNewLevel "plt00010" theta 297.0 317.0)
# Rayleigh damping toward an input sounding on a level that a regrid remakes at t = 10: its
# targets were reset to the problem defaults (300 K, U = V = 0), and theta in the damping layer
# was relaxed toward 300 K instead of the sounding's 309 to 310 K (erf-model/ERF#5142)
add_test_column_bounds(RegridKeepsRayleighSounding "plt00100" 900.0 "theta" "308.5" "310.5")
# Anelastic EB cylinder through the bottom wall on two levels: w below the wall was never filled
# on level 1, and its first step diverged (erf-model/ERF#4876)
add_test_field_bounds(EB_SquareCylinder_AnelasticAMR "plt00004" x_velocity -0.5 3.0)
# The same with the refined patch 0.46 from the cylinder: on 2 ranks the singular level-1
# projection stalled when its BiCGStab bottom solve broke down at roundoff, and the run aborted
add_test_field_bounds(EB_SquareCylinder_AnelasticAMR_NarrowPatch "plt00004" x_velocity -0.5 3.0)
# The EB strain, stress and diffusion kernels have no map factors, so EB with diffusion and map
# factors other than one is refused at initialization (#5359)
add_test_abort(EB_Diffusion_MapFactor_Abort
    ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SquareCylinder_AnelasticAMR EB_SquareCylinder_AnelasticAMR.i
    "EB terrain with diffusion does not support map factors other than one"
    "erf.test_mapfactor_amp=0.1")
# An EB level made by regrid (erf-model/ERF#5033): level 1 does not exist at the start, the
# regrid after step 1 makes it from level 0 and a later regrid changes its grids. The EB
# factories were built after the new level's state needed them, and the faces between covered
# cells kept uninitialized velocities. The log must show both regrids, and w must stay of the
# size of the flow (|w| < 1e-3) while reaching past 1e-5 both ways.
if(NOT WIN32)
  set(TEST_NAME EB_RegridNewLevel)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
  set(_w "${FEXTREMA_EXE} -v z_velocity plt00006 | awk '$1 == \"z_velocity\" { n++; if ($2 < -1e-3 || $3 > 1e-3 || $2 > -1e-5 || $3 < 1e-5) bad++ } END { exit (n == 1 && bad == 0) ? 0 : 1 }'")
  add_test(${TEST_NAME} sh -c
      "rm -rf plt00006 && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && grep -q 'NEW BA FROM COARSE AT LEVEL 1' ${_log} && grep -q 'REMAKING WITH NEW BA AT LEVEL 1' ${_log} && ${_w}")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
  unset(TEST_NAME)
endif()
# A refined patch below the inversion takes the coarse level's PBL height (~513 m), not its own
add_test_field_bounds(PBLH_FinePatch "plt2d00004" pblh 450.0 600.0)

# RANS wall distance on levels a regrid makes (#4691): level 1 is added after step 1 and
# moved after step 3, and walldist over both levels must lie between half a level-1 cell
# (8 m) and the top level-0 cell center (1008 m), reaching 8 m so level 1 is in the file.
# Before the fix level 1 kept the bogus_large_value its new grids were set to.
add_test_field_bounds(RANS_WallDist_Regrid "plt00004" walldist 7.99 1008.01 MIN_HI 8.01)
# The same deck stopped after step 2, when level 1 has only been added from level 0
set(TEST_FILES_DIR RANS_WallDist_Regrid)
add_test_field_bounds(RANS_WallDist_NewLevel "plt00002" walldist 7.99 1008.01 MIN_HI 8.01)
unset(TEST_FILES_DIR)
# A column whose bulk Richardson number never reaches Ribcr takes the top of the scan, capped
# at 0.9 z(khi) = 907.2 m; YSU and MRF gave it the floor, 16 m then (erf-model/ERF#4458)
add_test_field_bounds(PBL_NoCrossing_YSU "plt2d00002" pblh 907.1 907.3)
add_test_field_bounds(PBL_NoCrossing_MRF "plt2d00002" pblh 907.1 907.3)
# YSU columns whose surface cell is already above Ribcr take the floor, the top face of the
# first cell (32 m), and the others 907.2 m; the interpolation divided 0 by 0 there and the run
# stopped at the floating-point trap.  Both ends are required, so the test also fails where no
# trap fires (#4458).  The floor was the first cell center, 16 m, on this constant-dz mesh
# before erf-model/ERF#5252
add_test_field_bounds(PBL_SurfaceCrossing_YSU "plt2d00002" pblh 31.99 907.3
                      MIN_HI 32.01 MAX_LO 907.1)
# The same floor on other mesh types (#5252): a stretched mesh with ratio 1 has the same 32 m
# levels and the same 32 m floor; a graded mesh with a 20 m first cell has a 20 m floor (the
# mid-point of its first two cell centers is 20.14 m) and 0.9 z(khi) = 900.06 m
set(TEST_FILES_DIR PBL_SurfaceCrossing_YSU)
add_test_field_bounds(PBL_SurfaceCrossing_YSU_Stretched "plt2d00002" pblh 31.99 907.3
                      MIN_HI 32.01 MAX_LO 907.1)
add_test_field_bounds(PBL_SurfaceCrossing_YSU_Graded "plt2d00002" pblh 19.99 900.1
                      MIN_HI 20.01 MAX_LO 900.0)
# MRF has the same floor on the same three meshes.  Its floor was the first cell center
# (at least 10 m) before: the minimum was 16 m, 16 m and 11.8 m here
add_test_field_bounds(PBL_SurfaceCrossing_MRF "plt2d00002" pblh 31.99 907.3
                      MIN_HI 32.01 MAX_LO 907.1)
add_test_field_bounds(PBL_SurfaceCrossing_MRF_Stretched "plt2d00002" pblh 31.99 907.3
                      MIN_HI 32.01 MAX_LO 907.1)
add_test_field_bounds(PBL_SurfaceCrossing_MRF_Graded "plt2d00002" pblh 19.99 900.1
                      MIN_HI 20.01 MAX_LO 900.0)
unset(TEST_FILES_DIR)
# YSU PBL height over a stable sounding (theta = 300 K + 0.01 K/m z, 5 m/s), on a constant-dz
# mesh and on a stretched mesh with ratio 1 that has the same 32 m levels.  With the height in
# the bulk Richardson number measured from the ground, Rib_k = g z_k (theta_k - theta_1) /
# (|U|^2 theta_1) crosses Ribcr = 0.25 at 146.3 m on both.  Before erf-model/ERF#5167 the
# stretched mesh measured z_k from the first cell center and gave 153.6 m
add_test_field_bounds(PBL_RibHeight_YSU "plt2d00002" pblh 146.0 146.6)
set(TEST_FILES_DIR PBL_RibHeight_YSU)
add_test_field_bounds(PBL_RibHeight_YSU_Stretched "plt2d00002" pblh 146.0 146.6)
# The same over a heated surface (0.2 K m/s), where the first guess feeds the corrector:
# 230.0 m on both meshes with HGAMT active in all three RK stages (230.5 m without it; 233.6 m
# before erf-model/ERF#5167, and 229.0 m with only the corrector fixed), and the same 230.0 m
# when vertical diffusion is purely explicit (erf.vert_implicit_fac = 0; erf-model/ERF#5586)
add_test_field_bounds(PBL_RibHeight_YSU_Heated "plt2d00002" pblh 229.6 230.6)
add_test_field_bounds(PBL_RibHeight_YSU_Heated_Stretched "plt2d00002" pblh 229.6 230.6)
add_test_field_bounds(PBL_RibHeight_YSU_Heated_Explicit "plt2d00002" pblh 229.8 230.2)
unset(TEST_FILES_DIR)
# YSU cloud PBLH extension with the entrainment term off (erf-model/ERF#5191). The PBL-top cell
# (z = 496 m, dz = 32 m) is cloudy, so erf.enable_ysu_cloud_pblh raises the PBL-top index by one
# and that cell takes the in-PBL diffusivity. Its top face is above the PBL height, so the
# K profile term vanishes and Kmv = rho (0.1 + 0.001 dz) = 0.132 rho = 0.14454, against the
# free-atmosphere floor 0.1 rho = 0.10950 without the extension (0.14497 and 0.10983 before
# HGAMT entered the theta solve). Before the fix the extension
# was skipped whenever erf.enable_ysu_entrainment = false and the first test gave 0.10983.
# The second test switches the extension off, and the third keeps it with the entrainment
# term on (0.14456; the entrainment diffusivity goes to the cell above). The second and third
# gave the same values before the fix: they pin the behavior the fix must not change. The
# bounds are 3.5 percent wide, since the value carries the density, and the two outcomes
# differ by 32 percent.
add_test_column_bounds(PBL_CloudTop_YSU "plt00003" 480 "Kmv" "0.140" "0.150" Z_MAX 512 N_CELLS 1)
set(TEST_FILES_DIR PBL_CloudTop_YSU)
add_test_column_bounds(PBL_CloudTop_YSU_NoExtension "plt00003" 480 "Kmv" "0.105" "0.115" Z_MAX 512 N_CELLS 1
                       INPUT PBL_CloudTop_YSU.i OPTIONS "erf.enable_ysu_cloud_pblh=false")
add_test_column_bounds(PBL_CloudTop_YSU_Entrainment "plt00003" 480 "Kmv" "0.140" "0.150" Z_MAX 512 N_CELLS 1
                       INPUT PBL_CloudTop_YSU.i OPTIONS "erf.enable_ysu_entrainment=true")
unset(TEST_FILES_DIR)
# Shin-Hong partitioning and Boutle diffusivity blending must not both be enabled on YSU
add_test_abort(PBL_YSU_GrayZoneMutuallyExclusive ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBL_NoCrossing_YSU
               PBL_NoCrossing_YSU.i
               "erf.enable_ysu_shinhong and erf.pbl_blend_length > 0 cannot both be enabled"
               "erf.enable_ysu_shinhong=true erf.pbl_blend_length=750.0")
# A negative cloud threshold would count clear air as cloud
add_test_abort(PBL_YSU_NegativeCloudThreshold ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBL_CloudTop_YSU
               PBL_CloudTop_YSU.i
               "erf.ysu_qcloud_threshold must not be negative"
               "erf.ysu_qcloud_threshold=-1.0e-4")
# Keys read only by the original YSU, which the former YSUNew replaced: they must stop the
# run rather than be ignored
add_test_abort(PBL_YSU_RemovedKey ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBL_NoCrossing_YSU
               PBL_NoCrossing_YSU.i
               "erf.pbl_ysu_unst_Ribcr has been removed along with the original YSU scheme"
               "erf.pbl_ysu_unst_Ribcr=0.0")
# The switch between two forms of the YSU PBL-height floor is retired with the single floor
# of erf-model/ERF#5252: it must stop the run rather than be ignored
add_test_abort(PBL_YSU_RemovedFloorKey ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBL_NoCrossing_YSU
               PBL_NoCrossing_YSU.i
               "erf.enable_ysu_terrain_pblh_floor has been removed"
               "erf.enable_ysu_terrain_pblh_floor=false")
# most.pblh_calc = YSU takes the PBL height from the YSU scheme: with another PBL scheme
# the height used would not be the YSU one, and with none it keeps its bogus initial value
add_test_abort(PBL_YSU_PblhCalcNeedsPBLType ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBL_NoCrossing_YSU
               PBL_NoCrossing_YSU.i
               "erf.most.pblh_calc = YSU takes its PBL height from erf.pbl_type = YSU"
               "erf.pbl_type=MRF")
# EB diffusion does not carry nonlocal PBL countergradient fluxes: reject YSU/MRF countergradient
# on EB rather than silently dropping the countergradient terms
add_test_abort(PBL_YSU_CountergradientWithEB ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBL_NoCrossing_YSU
               PBL_NoCrossing_YSU.i
               "erf.enable_ysu_countergradient is not supported with erf.terrain_type = EB"
               "erf.terrain_type=EB eb2.geometry=all_regular")
add_test_abort(PBL_MRF_CountergradientWithEB ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBL_NoCrossing_YSU
               PBL_NoCrossing_YSU.i
               "erf.enable_mrf_countergradient is not supported with erf.terrain_type = EB"
               "erf.terrain_type=EB eb2.geometry=all_regular erf.pbl_type=MRF erf.most.pblh_calc=MRF erf.enable_mrf_countergradient=true")
# k-eqn RANS canopy terms in a uniform, fully forested box: one step of the wind (drag with
# density) and of k (wake production, short-circuit sink, length cap, implicit dissipation)
# against the closed-form stage solution in the deck. The wall at the bottom (needed for the
# RANS wall distance) reaches three cells in one step, so the check starts at z = 45 m.
# Reference: U 4.8780542453793183, k 1.0110471279453457. The bounds are 1e-8 relative, well
# above round-off and differences in FMA contraction, and far below the change of any term
# (without the density in the drag, U moves by 0.4 %; with the explicit dissipation, k by
# 0.8 %). They are too tight for single precision, so the test runs in double precision only.
if(ERF_PRECISION STREQUAL "DOUBLE")
  add_test_column_bounds(ForestCanopyRANS_Uniform "plt00001" 45
      "x_velocity,KE" "4.87805419660,1.01104711783" "4.87805429416,1.01104713806")
endif()
# A stretched mesh starts at geometry.prob_lo[2] = -1, so the cell-center z_phys runs from -0.9375
# to 0.9375.  With the flat surface left at 0 the column was squashed onto 0 to 1 and reached
# 0.96875 (erf-model/ERF#4442).
add_test_column_bounds(StretchedProbLo_Poiseuille "plt00000" -10 "z_phys" "-0.9375001" "0.9375001")
# A regrid keeps the time averages (erf-model/ERF#3917).  The state is a uniform wind turned by
# Coriolis, so both levels carry the same values; at t = 50 s the fine grids move, and before the
# fix the remade level restarted its averages from zero (u_t_avg on the fine level near -0.3
# against 4.1 on the coarse level).  The center column crosses the fine region.
add_test_column_bounds(RegridKeepsTimeAverages "plt00100" -10 "u_t_avg,u_mean,uu_mean"
    "4.0,3.95,39.0" "4.2,4.15,39.7")
# A refined patch aloft (256-768 m) has no column at the ground: it takes level 0's height (~461 m), not zero
add_test_field_bounds(PBLH_PatchAloft "plt2d00004" pblh 400.0 600.0)
# Native WDM6 surface snow from the fallout through the bottom face, not the fall speed there:
# ~0.009 mm after 100 s, where the fall speeds gave ~8,600 mm (erf-model/ERF#4364)
add_test_field_bounds(WDM6_ColdBubble_SnowAccum "plt00200" snow_accum 0.0 1.0)
# The same bubble on two levels, with a fine patch over it that stops short of the ground: a
# smoke test of WDM6's rain-number (RhoQ9) sedimentation fluxes across coarse/fine faces
# (#5629). The patch exists from t = 0, which the Bubble initializer used to refuse. The run
# must finish with rain number present (max ~4.5e4 m^-3 at t = 72.8 s). The minimum is
# -0.465 m^-3, in the coarse cell under the patch's bottom face, which the reflux leaves
# negative (erf-model/ERF#5652); raise LO to 0 once that is fixed.
set(TEST_FILES_DIR WDM6_ColdBubble_SnowAccum)
add_test_field_bounds(WDM6_ColdBubble_SnowAccum_TwoLevel "plt00200" nr -1.0 1.0e6
                      MAX_LO 1.0e4 INPUT WDM6_ColdBubble_SnowAccum_TwoLevel.i)
unset(TEST_FILES_DIR)
# The same patch on one box and on 8 x 8 columns: the coarse heights the patch takes, and the
# length cap and eddy viscosity they set, must not depend on the decomposition
add_test_box_parity(PBLH_FinePatch_BoxParity PBLH_FinePatch "plt00004"
    COMMON_OPTIONS "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/PBLH_FinePatch_BoxParity/sounding_inversion"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64")
# An L-shaped level 1 aloft on its own grids and with those grids split in z (and level 0 in x):
# (rho w) takes the coarse level's rate of change only on the coarse/fine z-faces, so a face
# between two boxes of level 1 is advanced as it is inside a box (erf-model/ERF#5653).  Dry and
# compressible without substeps, the two runs agree to the last bit; before the fix the split run
# differed by 1e-3 in z_velocity after 5 steps.  Level 1 exists from t = 0, on boxes that hold
# part of the column.
add_test_box_parity(FineLevelZSplitParity FineLevelZSplitParity "plt00005"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.no_box_split_dir=-1 amr.max_grid_size_x=50 amr.max_grid_size_y=1024 amr.max_grid_size_z=1024 8")
endif()
endif()

# Debug regression test with lower tolerance
function(add_test_d TEST_NAME TEST_DIR TEST_EXE PLTFILE)
    set(options )
    set(oneValueArgs "INPUT_SOUNDING" "RUNTIME_OPTIONS")
    set(multiValueArgs )
    cmake_parse_arguments(ADD_TEST_D "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    setup_test()

    set(RUNTIME_OPTIONS "${ADD_TEST_D_RUNTIME_OPTIONS}")
    if(NOT "${ADD_TEST_D_INPUT_SOUNDING}" STREQUAL "")
      string(APPEND RUNTIME_OPTIONS "erf.input_sounding_file=${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_D_INPUT_SOUNDING}")
    endif()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)
    set(FCOMPARE_TOLERANCE "-r 3.0e-9 --abs_tol 3.0e-9")
    set(FCOMPARE_FLAGS "--abort_if_not_all_found -a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${MPI_FCOMP_COMMANDS} ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${PLOT_GOLD} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_d)

# Stationary test -- compare with time 0
function(add_test_0 TEST_NAME TEST_DIR TEST_EXE PLTFILE)
    set(options )
    set(oneValueArgs "INPUT_SOUNDING" "RUNTIME_OPTIONS")
    set(multiValueArgs )
    cmake_parse_arguments(ADD_TEST_0 "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    setup_test()

    set(RUNTIME_OPTIONS "${ADD_TEST_0_RUNTIME_OPTIONS}")
    if(NOT "${ADD_TEST_0_INPUT_SOUNDING}" STREQUAL "")
      string(APPEND RUNTIME_OPTIONS "erf.input_sounding_file=${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_0_INPUT_SOUNDING}")
    endif()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)
    set(FCOMPARE_TOLERANCE "-r 1e-14 --abs_tol 1.0e-14")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i erf.input_sounding_file=${CURRENT_TEST_BINARY_DIR}/input_sounding ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${MPI_FCOMP_COMMANDS} ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${CURRENT_TEST_BINARY_DIR}/plt00000 ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_0)

# Regression test for land surface models
function(add_test_lsm TEST_NAME TEST_DIR TEST_EXE)
    set(options )
    set(oneValueArgs "INPUT_SOUNDING" "RUNTIME_OPTIONS")
    set(multiValueArgs PLTFILES "EXTRA_FILES" "LABELS")
    cmake_parse_arguments(ADD_TEST_LSM "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    # Check additional external files before creating the test directory.
    foreach(EXTRA_FILE IN LISTS ADD_TEST_LSM_EXTRA_FILES)
        if(NOT EXISTS "${EXTRA_FILE}")
            message(WARNING
                "Skipping LSM test '${TEST_NAME}': extra file does not exist: "
                "'${EXTRA_FILE}'")
            return()
        endif()
    endforeach()

    setup_test()

    set(RUNTIME_OPTIONS "${ADD_TEST_LSM_RUNTIME_OPTIONS}")
    if(NOT "${ADD_TEST_LSM_INPUT_SOUNDING}" STREQUAL "")
      string(APPEND RUNTIME_OPTIONS "erf.input_sounding_file=${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_LSM_INPUT_SOUNDING}")
    endif()

    # Copy any additional external files needed to the test directory
    foreach(EXTRA_FILE IN LISTS ADD_TEST_LSM_EXTRA_FILES)
        message(DEBUG " -- Copying extra file '${EXTRA_FILE}' to test directory '${CURRENT_TEST_BINARY_DIR}'")
        file(COPY "${EXTRA_FILE}" DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
    endforeach()

    if (ADD_TEST_LSM_LABELS)
        set(test_labels "")
        foreach(LABEL ${ADD_TEST_LSM_LABELS})
            list(APPEND test_labels "${LABEL}")
        endforeach()
    else()
        set(test_labels "regression")
    endif()

    get_property(_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
    if(WIN32 AND _multi_config)
        set(TEST_EXE "${PROJECT_BINARY_DIR}/Exec/${TEST_DIR}/*/${TEST_EXE}.exe")
    else()
        set(TEST_EXE "${PROJECT_BINARY_DIR}/Exec/${TEST_DIR}/${TEST_EXE}${CMAKE_EXECUTABLE_SUFFIX}")
    endif()

    set(FCOMPARE_TOLERANCE "-r ${ERF_TEST_FCOMPARE_RTOL} --abs_tol ${ERF_TEST_FCOMPARE_ATOL}")
    set(FCOMPARE_FLAGS "--abort_if_not_all_found -a ${FCOMPARE_TOLERANCE}")

    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log")
    # These tests are gated on external input data, so their reference plotfiles are not carried
    # in Tests/ERFGoldFiles either.  Compare against whichever ones the configured gold directory
    # actually has, and run the rest to completion as smoke tests rather than failing every run on
    # a reference that is not there -- fcompare is invoked with --abort_if_not_all_found.
    foreach(PLTFILE ${ADD_TEST_LSM_PLTFILES})
        if(EXISTS "${PLOT_GOLD}/${PLTFILE}")
            set(test_command "${test_command} && ${MPI_FCOMP_COMMANDS} ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${PLOT_GOLD}/${PLTFILE} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")
        else()
            message(STATUS
                " -- LSM test '${TEST_NAME}': no gold file '${PLOT_GOLD}/${PLTFILE}', "
                "running without a plotfile comparison")
        endif()
    endforeach()
    message(DEBUG "TEST COMMAND FOR '${TEST_NAME}': ${test_command}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "${test_labels}"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_lsm)

# SDM regression test
function(add_test_sdm TEST_NAME TEST_DIR TEST_EXE PLTFILE TEST_RTOL TEST_ATOL)
    set(options )
    set(oneValueArgs "INPUT_SOUNDING" "RUNTIME_OPTIONS")
    set(multiValueArgs )
    cmake_parse_arguments(ADD_TEST_SDM "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    setup_test()

    set(RUNTIME_OPTIONS "${ADD_TEST_SDM_RUNTIME_OPTIONS}")
    if(NOT "${ADD_TEST_SDM_INPUT_SOUNDING}" STREQUAL "")
      string(APPEND RUNTIME_OPTIONS "erf.input_sounding_file=${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_SDM_INPUT_SOUNDING}")
    endif()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    if(ERF_SDM_SMOKE_ONLY)
        # No gold file is available for this case here, so run it to completion
        # and let assertions and aborts be the check.
        set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log")
        set(TEST_LABELS "smoke")
    else()
        set(FCOMPARE_TOLERANCE "--rel_tol ${TEST_RTOL} --abs_tol ${TEST_ATOL}")
        set(FCOMPARE_FLAGS "--abort_if_not_all_found --allow_diff_grids ${FCOMPARE_TOLERANCE}")
        set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${MPI_FCOMP_COMMANDS} ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${PLOT_GOLD} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")
        set(TEST_LABELS "regression")
    endif()

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "${TEST_LABELS}"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_sdm)

if(ERF_ENABLE_PARTICLES AND Python3_Interpreter_FOUND)
    set(_species_input "${CMAKE_CURRENT_SOURCE_DIR}/test_files/SDM_SpeciesDiffusion")
    set(_species_mpi_exec "")
    set(_species_ranks 1)
    if(ERF_ENABLE_MPI)
        set(_species_mpi_exec "${MPIEXEC_EXECUTABLE}")
        set(_species_ranks ${ERF_TEST_NRANKS})
    endif()
    string(JOIN " " _species_mpi_preflags ${MPIEXEC_PREFLAGS})
    if(ERF_PRECISION STREQUAL "SINGLE")
        set(_species_tol 2.e-5)
        set(_species_atol 2.e-8)
    else()
        set(_species_tol 2.e-11)
        set(_species_atol 2.e-14)
    endif()
    foreach(_case
        # Motivation: A stiff vapor slab must diffuse conservatively through the
        # real SDM handoff, agree with resolved explicit evolution, and leave
        # particle condensate unchanged rather than independently diffusing it.
        column
        # Motivation: Coarse/fine stage ghosts and reflux must conserve composite
        # species mass while particle condensate is counted on its owning level.
        amr
        # Motivation: Active phase change must exchange vapor and particle mass
        # without creating or losing their combined species reservoir.
        phase
        # Motivation: Removing and recreating fine coverage must preserve particle
        # mass and refresh diagnostic condensate on the new composite hierarchy.
        regrid
        # Motivation: The same changing hierarchy must conserve represented mass
        # when AMR splitting, merging and empty-cell repopulation are enabled.
        regrid_splitmerge
        # Motivation: Refined and interface-crossing injection must establish
        # finest-level ownership even without advection, conserve analytic input
        # mass, and agree with independent particle budgets with split/merge on/off.
        injection
        # Motivation: The injection ownership invariant must hold before phase
        # change, not only before end-of-step deposition, while conserving the
        # injected vapor-plus-particle reservoir across the same option matrix.
        injection_phase
        # Motivation: Refinement must not duplicate the prescribed initial
        # population. Initial phase relaxation must run only after ownership
        # and retain the conserved vapor/particle exchange before timestep 1.
        initialization)
        set(_species_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/SDM_SpeciesDiffusion_${_case}")
        file(MAKE_DIRECTORY "${_species_dir}")
        add_test(NAME SDM_SpeciesDiffusion_${_case}
            COMMAND "${Python3_EXECUTABLE}" "${_species_input}/check_species_diffusion.py"
                "--exe=$<TARGET_FILE:erf_exec>"
                "--input=${_species_input}/SDM_SpeciesDiffusion.i"
                "--reader-dir=${PROJECT_SOURCE_DIR}/Exec/Tools"
                "--case=${_case}" "--tolerance=${_species_tol}"
                "--mpi-exec=${_species_mpi_exec}"
                "--mpi-numproc-flag=${MPIEXEC_NUMPROC_FLAG}"
                "--mpi-preflags=${_species_mpi_preflags}" "--ranks=${_species_ranks}")
        set_tests_properties(SDM_SpeciesDiffusion_${_case} PROPERTIES
            WORKING_DIRECTORY "${_species_dir}" TIMEOUT 600
            PROCESSORS ${_species_ranks} LABELS "regression;diffusion;particles"
            ATTACHED_FILES_ON_FAIL "${_species_dir}/implicit/simulation.log;${_species_dir}/explicit/simulation.log")
    endforeach()
    foreach(_case
        # Motivation: Stiff phase exchange must conserve vapor plus particle
        # mass with anelastic base pressure and the configured heat capacity.
        phase
        # Motivation: Changing fine coverage with split/merge enabled must
        # preserve represented mass and refresh anelastic condensate diagnostics.
        regrid_splitmerge
        # Motivation: Anelastic initial relaxation must retain vapor and latent
        # exchange without duplicating particle mass in refined regions.
        initialization)
        set(_anelastic_name "SDM_Anelastic_${_case}")
        set(_anelastic_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/${_anelastic_name}")
        file(MAKE_DIRECTORY "${_anelastic_dir}")
        add_test(NAME ${_anelastic_name}
            COMMAND "${Python3_EXECUTABLE}" "${_species_input}/check_species_diffusion.py"
                "--exe=$<TARGET_FILE:erf_exec>"
                "--input=${_species_input}/SDM_SpeciesDiffusion.i"
                "--reader-dir=${PROJECT_SOURCE_DIR}/Exec/Tools"
                "--case=${_case}" "--tolerance=${_species_tol}" --anelastic
                "--mpi-exec=${_species_mpi_exec}"
                "--mpi-numproc-flag=${MPIEXEC_NUMPROC_FLAG}"
                "--mpi-preflags=${_species_mpi_preflags}" "--ranks=${_species_ranks}")
        set_tests_properties(${_anelastic_name} PROPERTIES
            WORKING_DIRECTORY "${_anelastic_dir}" TIMEOUT 600
            PROCESSORS ${_species_ranks} LABELS "regression;anelastic;particles")
    endforeach()
    # Motivation: Diagnostics files must carry the step and time of the state they
    # hold, also at the start of a restarted run.
    set(_diag_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/SDM_DiagnosticsRestart")
    file(MAKE_DIRECTORY "${_diag_dir}")
    set(_diag_binned "")
    if(ERF_ENABLE_ML_UPHYS_DIAGNOSTICS)
        set(_diag_binned "--expect-binned")
    endif()
    add_test(NAME SDM_DiagnosticsRestart
        COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_files/SDM_DiagnosticsRestart/check_diagnostics_restart.py"
            "--exe=$<TARGET_FILE:erf_exec>"
            "--input=${_species_input}/SDM_SpeciesDiffusion.i"
            "--mpi-exec=${_species_mpi_exec}"
            "--mpi-numproc-flag=${MPIEXEC_NUMPROC_FLAG}"
            "--mpi-preflags=${_species_mpi_preflags}" "--ranks=${_species_ranks}"
            ${_diag_binned})
    set_tests_properties(SDM_DiagnosticsRestart PROPERTIES
        WORKING_DIRECTORY "${_diag_dir}" TIMEOUT 600
        PROCESSORS ${_species_ranks} LABELS "regression;restart;particles"
        ATTACHED_FILES_ON_FAIL "${_diag_dir}/straight/simulation.log;${_diag_dir}/restart_2/simulation.log;${_diag_dir}/restart_3/simulation.log")
    # Local, multiplicity-weighted liquid spectra should be independent of domain diagnostics.
    set(_probe_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/SDM_DSDProbes")
    file(MAKE_DIRECTORY "${_probe_dir}")
    add_test(NAME SDM_DSDProbes COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_files/SDM_DSDProbes/check_dsd_probes.py"
        "--exe=$<TARGET_FILE:erf_exec>" "--input=${_species_input}/SDM_SpeciesDiffusion.i"
        "--mpi-exec=${_species_mpi_exec}" "--mpi-numproc-flag=${MPIEXEC_NUMPROC_FLAG}"
        "--mpi-preflags=${_species_mpi_preflags}" "--ranks=${_species_ranks}")
    set_tests_properties(SDM_DSDProbes PROPERTIES WORKING_DIRECTORY "${_probe_dir}"
        TIMEOUT 600 PROCESSORS ${_species_ranks} LABELS "regression;restart;particles")
    set(_wall_interp_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/CloudChamber_SDM_WallInterp")
    file(MAKE_DIRECTORY "${_wall_interp_dir}")
    add_test(NAME CloudChamber_SDM_WallInterp COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_files/CloudChamber_SDM_WallInterp/check_sdm_wall_interp.py"
        "--exe=$<TARGET_FILE:erf_exec>"
        "--input=${CMAKE_CURRENT_SOURCE_DIR}/test_files/CloudChamber_SDM_WallInterp/CloudChamber_SDM_WallInterp.i"
        "--mpi-exec=${_species_mpi_exec}" "--mpi-numproc-flag=${MPIEXEC_NUMPROC_FLAG}"
        "--mpi-preflags=${_species_mpi_preflags}" "--ranks=${_species_ranks}")
    set_tests_properties(CloudChamber_SDM_WallInterp PROPERTIES WORKING_DIRECTORY "${_wall_interp_dir}"
        TIMEOUT 600 PROCESSORS ${_species_ranks} LABELS "regression;particles")
    set(_anelastic_options "erf.input_sounding_file=${_species_input}/input_sounding erf.c_p=1200 erf.Cs=2 super_droplets_moisture.include_phase_change=true super_droplets_moisture.num_substeps_phase_change=2 super_droplets_moisture.initial_phase_change_relaxation=true super_droplets_moisture.initial_phase_change_relaxation_time=0.02")
    # Motivation: Restart reconstruction must preserve the active phase-change
    # trajectory with base pressure and a nondefault heat capacity.
    add_test_restart_parity(SDM_Anelastic_Restart SDM_SpeciesDiffusion 2 4
        COMMON_OPTIONS "${_anelastic_options} erf.compressibility_type=Anelastic"
        FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
    set(_anelastic_amr "amr.max_level=1 amr.ref_ratio=2 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo=0 0 0 erf.box1.in_box_hi=8 4 8 erf.regrid_int=1")
    # Motivation: An AMR restart on more MPI ranks must restore thermodynamics
    # and particle ownership on the resumed grid decomposition.
    add_test_restart_parity(SDM_Anelastic_AMRRestart SDM_SpeciesDiffusion 2 4
        COMMON_OPTIONS "${_anelastic_options} ${_anelastic_amr} erf.compressibility_type=Anelastic"
        CHK_NRANKS 1 RESTART_NRANKS ${_species_ranks}
        FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
    # Motivation: Both mixed mode orders must preserve per-level pressure
    # selection and checkpointed coarse condensate through restart and regridding.
    # Pure-mode cases cannot expose every coarse/fine coupling error.
    foreach(_modes "0 1" "1 0")
        string(REPLACE " " "" _mode_name "${_modes}")
        string(REPLACE "0" "FullyCompressible" _ctypes "${_modes}")
        string(REPLACE "1" "Anelastic" _ctypes "${_ctypes}")
        add_test_restart_parity(SDM_Anelastic_Mixed${_mode_name}Restart SDM_SpeciesDiffusion 2 4
            COMMON_OPTIONS "${_anelastic_options} ${_anelastic_amr} erf.compressibility_type=${_ctypes}"
            FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
    endforeach()
    # Motivation: Box boundaries and their ghost fills must not change the
    # base-pressure-driven particle and atmospheric evolution.
    add_test_box_parity(SDM_Anelastic_BoxParity SDM_SpeciesDiffusion plt00004
        COMMON_OPTIONS "${_anelastic_options} erf.compressibility_type=Anelastic"
        REFERENCE_OPTIONS "amr.max_grid_size=32"
        SPLIT_OPTIONS "amr.max_grid_size_x=4"
        FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
    # Motivation: Restart must preserve authoritative vapor and particle-owned
    # condensate so resumed diffusion matches uninterrupted evolution.
    add_test_restart_parity(SDM_SpeciesDiffusion_Restart SDM_SpeciesDiffusion 2 4
        COMMON_OPTIONS "erf.input_sounding_file=${_species_input}/input_sounding"
        FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
    # Motivation: Restart with AMR and regridding must also preserve particle-level
    # ownership and composite condensate, not just single-level field values.
    add_test_restart_parity(SDM_SpeciesDiffusion_AMRRestart SDM_SpeciesDiffusion 2 4
        COMMON_OPTIONS "erf.input_sounding_file=${_species_input}/input_sounding amr.max_level=1 amr.ref_ratio=2 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo=0 0 0 erf.box1.in_box_hi=8 4 8 erf.regrid_int=1"
        FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
    # Motivation: Resuming a relaxed initial population must not apply density
    # scaling or initial phase relaxation again to checkpointed particle mass.
    add_test_restart_parity(SDM_SpeciesDiffusion_InitialRelaxationRestart SDM_SpeciesDiffusion 2 4
        COMMON_OPTIONS "erf.input_sounding_file=${_species_input}/input_sounding amr.max_level=1 amr.ref_ratio=2 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo=0 0 0 erf.box1.in_box_hi=8 4 8 super_droplets_moisture.include_phase_change=true super_droplets_moisture.initial_phase_change_relaxation=true super_droplets_moisture.initial_phase_change_relaxation_time=0.02 erf.Cs=2"
        FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
    # Motivation: Species transport and particle projection must not depend on
    # whether the same physical domain is stored in one box or split boxes.
    add_test_box_parity(SDM_SpeciesDiffusion_BoxParity SDM_SpeciesDiffusion plt00004
        COMMON_OPTIONS "erf.input_sounding_file=${_species_input}/input_sounding"
        REFERENCE_OPTIONS "amr.max_grid_size=32"
        SPLIT_OPTIONS "amr.max_grid_size_x=4"
        FCOMPARE_RTOL ${_species_tol} FCOMPARE_ATOL ${_species_atol})
endif()

#=============================================================================
# Regression tests
#=============================================================================

if(ERF_ENABLE_TESTS AND ERF_ENABLE_MPI)
    # The checker is a small AMReX PlotFileData consumer and is built only
    # when regression tests are enabled.  All SHOC cases use explicit
    # state-update ownership settings in their input fixture.
    # DOUBLE keeps the historical strict fcompare oracle.  SINGLE uses the
    # field-aware comparator so the shared gold remains the scientific
    # reference while represented-float roundoff is bounded per field.
    if(ERF_PRECISION STREQUAL "SINGLE")
        set(_shoc_clear_gold_comparison "field_aware")
    else()
        set(_shoc_clear_gold_comparison "fcompare")
    endif()

    add_test_shoc_r(SHOC_Stable_Clear "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Stable_Clear"
        CHECK_MODE "stable_clear"
        GOLD_COMPARISON "${_shoc_clear_gold_comparison}"
        GOLD_MODE "stable_clear"
        LABELS regression shoc
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Stable_Cloud "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Stable_Cloud"
        CHECK_MODE "stable_cloud"
        GOLD_COMPARISON "field_aware"
        GOLD_MODE "stable_cloud"
        LABELS regression shoc
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Unstable_Clear_BOMEX "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Unstable_Clear_BOMEX"
        CHECK_MODE "unstable_clear"
        GOLD_COMPARISON "${_shoc_clear_gold_comparison}"
        GOLD_MODE "unstable_clear"
        LABELS regression shoc
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Unstable_Cloud_SatAdj "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Unstable_Cloud"
        INPUT_FILE "SHOC_Unstable_Cloud.i"
        CHECK_MODE "unstable_cloud"
        GOLD_COMPARISON "field_aware"
        GOLD_MODE "unstable_cloud"
        RUNTIME_OPTIONS "erf.moisture_model=SatAdj erf.buoyancy_type=1 "
        LABELS regression shoc microphysics
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Unstable_Cloud_NoCond "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Unstable_Cloud"
        INPUT_FILE "SHOC_Unstable_Cloud.i"
        CHECK_MODE "unstable_cloud_nocond"
        GOLD_COMPARISON "field_aware"
        GOLD_MODE "unstable_cloud_nocond"
        RUNTIME_OPTIONS "erf.moisture_model=MoistNoCondensation erf.buoyancy_type=1 "
        LABELS regression shoc microphysics
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Unstable_Cloud_SatAdj_Property "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Unstable_Cloud"
        INPUT_FILE "SHOC_Unstable_Cloud.i"
        CHECK_MODE "unstable_cloud"
        GOLD_COMPARISON "field_aware"
        GOLD_MODE "unstable_cloud"
        RUNTIME_OPTIONS "erf.moisture_model=SatAdj erf.buoyancy_type=1 "
        SKIP_GOLD
        LABELS regression shoc microphysics property
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Unstable_Cloud_NoCond_Property "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Unstable_Cloud"
        INPUT_FILE "SHOC_Unstable_Cloud.i"
        CHECK_MODE "unstable_cloud_nocond"
        GOLD_COMPARISON "field_aware"
        GOLD_MODE "unstable_cloud_nocond"
        RUNTIME_OPTIONS "erf.moisture_model=MoistNoCondensation erf.buoyancy_type=1 "
        SKIP_GOLD
        LABELS regression shoc microphysics property
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Unstable_Cloud_Kessler "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Unstable_Cloud"
        INPUT_FILE "SHOC_Unstable_Cloud_Kessler.i"
        CHECK_MODE "unstable_cloud_kessler"
        GOLD_COMPARISON "field_aware"
        GOLD_MODE "unstable_cloud_kessler"
        LABELS regression shoc microphysics
        TIMEOUT 600)
    add_test_shoc_r(SHOC_Unstable_Cloud_WSM6 "" "erf_exec" "plt00020"
        TEST_FILES_DIR "SHOC_Unstable_Cloud"
        INPUT_FILE "SHOC_Unstable_Cloud_WSM6.i"
        CHECK_MODE "unstable_cloud_wsm6"
        GOLD_COMPARISON "field_aware"
        GOLD_MODE "unstable_cloud_wsm6"
        LABELS regression shoc microphysics
        TIMEOUT 600)
    add_test_shoc_mutation(SHOC_Mutation_Disable_Tke_State_Update
        "erf.shoc.debug_disable_tke_state_update=true" rhoKE
        1.0e-3 1.0e-3 0.10)
    add_test_shoc_mutation(SHOC_Mutation_Disable_Theta_State_Update
        "erf.shoc.debug_disable_theta_state_update=true" theta
        1.0e-2 1.0e-2 0.05)
endif()

# These tests will all be built in Exec
add_test_plotfile_header(Plotfile3D_DryUnavailableSelection "" "erf_exec" "plt00000")
# A start from a custom binary file, with lateral forcing from files of the same format, on the
# standard executable (the files are synthetic; see test_files/CustomBinary)
add_test_r(CustomBinary                      ""  "erf_exec" "plt00010")
# The same start without lateral forcing: Coriolis and the eye tracker take the latitude and
# longitude of the file (it reads the file of the CustomBinary test from that test's directory)
add_test_r(CustomBinary_NoForcing           ""  "erf_exec" "plt00010")
# With surface forcing: the surface layer takes the SST and the land-sea mask of the surface
# files (in the CustomBinary test's directory)
add_test_r(CustomBinary_Surface              ""  "erf_exec" "plt00010")
# The same forcing with a start from an input sounding: the custom binary forcing works with
# any initial state
add_test_r(CustomBinary_SoundingForcing      ""  "erf_exec" "plt00010")
add_test_r(DensityCurrent                    ""  "erf_exec" "plt00010")
add_test_r(DensityCurrent_anelastic          ""  "erf_exec" "plt00010")
add_test_r(DensityCurrent_detJ2              ""  "erf_exec" "plt00010")
add_test_r(DensityCurrent_detJ2_nosub        ""  "erf_exec" "plt00020")
add_test_r(DensityCurrent_detJ2_MT           ""  "erf_exec" "plt00010")
# Velocity Verlet acoustic substeps (erf.substep_verlet) over a static terrain-fitted mesh
add_test_r(SubstepVerlet_WoABubble           ""  "erf_exec" "plt00010")
add_test_r(EkmanSpiral                       ""  "erf_exec" "plt00010")
add_test_r(IsentropicVortexStationary        ""  "erf_exec" "plt00010")
add_test_r(IsentropicVortexAdvecting         ""  "erf_exec" "plt00010")
# WENO7 momentum advection on one box and on 2 x 2 boxes must agree exactly: its stencil reads
# the velocities four cells out, and with only three ghost cells a box edge read outside the
# velocity array and the answer depended on the decomposition (erf-model/ERF#5161)
add_test_box_parity(IsentropicVortexAdvecting_WENO7_BoxParity IsentropicVortexAdvecting "plt00010"
    COMMON_OPTIONS "erf.dycore_horiz_adv_type=WENO7 erf.dryscal_horiz_adv_type=WENO7"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=24 amr.max_grid_size_y=24 amr.max_grid_size_z=64"
    FCOMPARE_RTOL "0.0"
    FCOMPARE_ATOL "0.0")
# Moist SineMassFlux with custom w subsidence and an Outflow top, on one box and on boxes
# stacked in z.  The answer must not depend on how the columns are split: PlaneAverage
# counted no box for the first plane of a box that sits on another (#5456), and the top
# boundary condition on w was skipped for a box that reaches the top but not the bottom (#5457).
# It needs more than one rank: when max_grid_size covers the domain in x and y, ERF makes the
# level-0 grids with amrex::decompose by the number of ranks, which ignores max_grid_size_z,
# so one rank gets one box and the comparison is trivial
if(ERF_ENABLE_MPI AND ERF_TEST_NRANKS GREATER 1)
add_test_box_parity(SineMassFlux_ZSplit_BoxParity SineMassFlux_ZSplit "plt00020"
    COMMON_OPTIONS "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/SineMassFlux_ZSplit_BoxParity/input_sounding"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=4 amr.max_grid_size_y=4 amr.max_grid_size_z=16")
endif()
# 6th-order numerical diffusion is deactivated (a nonzero erf.num_diff_coeff aborts; see IVA_NumDiff_Deactivated)
# add_test_r(IVA_NumDiff                       ""  "erf_exec" "plt00010")
add_test_r(MovingTerrain_nosub               ""  "erf_exec" "plt00020")
add_test_r(MovingTerrain_sub                 ""  "erf_exec" "plt00010")
# The moving-terrain acoustic substep (erf_substep_MT) with map factors that vary in x and y
# (#5359): its mass and (rho theta) fluxes divide by m_y and m_x and its divergence takes m_x m_y,
# so with a flow through a periodic, closed domain the mass and rho theta are conserved.  The
# surface is flat (prob.Ampl=0), so only the substep's map factors are tested; without them
# MASS drifts by 3e-7 in 20 steps
foreach(_q MASS "RHO THETA")
  string(REPLACE " " "" _qn "${_q}")
  add_test_conservation(Conservation_${_qn}_MovingTerrainSubstep_VaryingMapFactor ScalarDiffusion_Reflux "${_q}"
      OPTIONS "amr.max_level=0 max_step=20 erf.terrain_type=MovingFittedMesh prob.custom_terrain_type=MovingSineWave prob.Ampl=0 erf.use_lagged_delta_rt=false erf.test_mapfactor_amp=0.1 erf.molec_diff_type=None prob.U_0=10 prob.V_0=5")
endforeach()

# Problem setups measured from geometry.prob_lo (#4603, #4619, #4623) and the Poiseuille
# y-velocity perturbation (#4618). Each shift test writes the initial state twice, the
# second time with the domain moved; Tests/check_shift_invariance.py requires the second
# to be the first shifted by SHIFT cells in x. MovingTerrain: half a wavelength (50 m, 10
# cells); before the fix the terrain and w ignored prob_lo while u used it (z_velocity off
# by 2x its size). ScalarAdvDiff: one domain length in x, y and z with prob_type 12 (an
# ellipse in x-z) and xc_frac = zc_frac = 0.25; before the fix the center was
# frac * (lo + hi) and the blob moved by 0.5 domain lengths in x and z.
function(add_test_shift_invariance TEST_NAME TEST_FILES_DIR SHIFT VARS OPTIONS_A OPTIONS_B)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    # Extra checker arguments (e.g. --offset -500 --offset-vars z_phys) arrive as a CMake list;
    # spliced into the sh -c string as is, its ;-separators would end the command
    string(REPLACE ";" " " _extra_args "${ARGN}")
    set(_run "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i max_step=0 erf.plot_int_1=1 erf.check_int=-1")
    add_test(${TEST_NAME} sh -c
      "${_run} erf.plot_file_1=pltA ${OPTIONS_A} > ${CURRENT_TEST_BINARY_DIR}/runA.log 2>&1 && ${_run} erf.plot_file_1=pltB ${OPTIONS_B} > ${CURRENT_TEST_BINARY_DIR}/runB.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_shift_invariance.py ${CURRENT_TEST_BINARY_DIR}/pltA00000 ${CURRENT_TEST_BINARY_DIR}/pltB00000 --shift ${SHIFT} --vars ${VARS} --tol 1e-12 ${_extra_args}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/runA.log;${CURRENT_TEST_BINARY_DIR}/runB.log")
endfunction(add_test_shift_invariance)

# A moving lower surface (erf.most.surface_current) over water on a horizontally uniform case
# without gravity or rotation, run twice: with the wind and the surface current both faster by
# (2, 1) m/s, and with neither. The surface layer sees the same relative wind, so after a few
# steps the second run is the first seen from a frame moving at (2, 1) m/s
# (Tests/check_frame_change.py): its velocities, profile and all, and its 10 m winds are the
# first's less (2, 1) m/s.  Ignoring the current, applying it with the wrong sign or to the wrong
# component changes the surface stress and so the profile; not adding it back changes the 10 m
# winds.
function(add_test_surface_current_galilean TEST_NAME TEST_FILES_DIR)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_run "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i 'amr.n_cell=8 8 64' erf.is_land=0 max_step=5 erf.plot_int_1=5 erf.plot2d_int_1=5 'erf.plot2d_vars_1=u_10m v_10m' erf.check_int=-1")
    set(_check "${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_frame_change.py --tol 1e-12")
    add_test(${TEST_NAME} sh -c
      "${_run} erf.plot_file_1=pltA erf.plot2d_file_1=plt2dA prob.U_0=12 prob.V_0=3 'erf.most.surface_current=2 1' > ${CURRENT_TEST_BINARY_DIR}/runA.log 2>&1 && ${_run} erf.plot_file_1=pltB erf.plot2d_file_1=plt2dB prob.U_0=10 prob.V_0=2 > ${CURRENT_TEST_BINARY_DIR}/runB.log 2>&1 && ${_check} ${CURRENT_TEST_BINARY_DIR}/pltA00005 ${CURRENT_TEST_BINARY_DIR}/pltB00005 --field x_velocity=-2 --field y_velocity=-1 && ${_check} ${CURRENT_TEST_BINARY_DIR}/plt2dA00005 ${CURRENT_TEST_BINARY_DIR}/plt2dB00005 --field u_10m=-2 --field v_10m=-1")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/runA.log;${CURRENT_TEST_BINARY_DIR}/runB.log")
endfunction(add_test_surface_current_galilean)

function(add_test_v_perturbation TEST_NAME EXPECT OPTIONS)
    set(TEST_FILES_DIR Poiseuille_PertV)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(${TEST_NAME} sh -c
      "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/Poiseuille_PertV.i ${OPTIONS} > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_v_perturbation.py ${CURRENT_TEST_BINARY_DIR}/plt00000 --expect ${EXPECT}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
endfunction(add_test_v_perturbation)

if(NOT WIN32 AND ERF_TEST_PYTHON)
  add_test_shift_invariance(MovingTerrain_ShiftInvariance MovingTerrain_nosub 10
      "x_velocity z_velocity z_phys" "" "'geometry.prob_lo=50 0 0'")
  add_test_shift_invariance(ScalarAdvDiff_CenterShiftInvariance ScalarAdvectionUniformU 0
      "rhoadv_0" "prob.prob_type=12 prob.rad_0=0.3 prob.xc_frac=0.25 prob.zc_frac=0.25"
      "prob.prob_type=12 prob.rad_0=0.3 prob.xc_frac=0.25 prob.zc_frac=0.25 'geometry.prob_lo=1 1 1'")
  # Couette (prob_type 1): u grows linearly with the height above the bottom, so moving
  # the bottom to z = 5 must leave it unchanged; before the fix it was divided by the
  # absolute top height and came out 16/21 of the first run's
  add_test_shift_invariance(CouetteFlow_ProbLoShiftInvariance CouetteFlow_x 0
      "x_velocity" "" "'geometry.prob_lo=0 0 5'")
  # The bottom of the domain is geometry.prob_lo[2] (#4445): moving prob_lo, prob_hi and the
  # hill down 500 m in z must move the whole terrain-fitted mesh down 500 m.  Before the fix
  # the STF and Sullivan transforms measured the terrain and the levels from z = 0
  foreach(_smoothing 1 2)
    add_test_shift_invariance(Terrain_ProbLoZShift_Smoothing${_smoothing} Terrain2Lev_STF_interp 0
        "z_phys" "amr.max_level=0 erf.terrain_smoothing=${_smoothing}"
        "amr.max_level=0 erf.terrain_smoothing=${_smoothing} 'geometry.prob_lo=-3200 0 -500' 'geometry.prob_hi=3200 400 2700' prob.z_offset=-500"
        --offset -500 --offset-vars z_phys)
  endforeach()
  # pert_delta_v alone gives a y-velocity perturbation; pert_delta_u alone does not
  add_test_v_perturbation(Poiseuille_PertV_Only "nonzero" "")
  add_test_v_perturbation(Poiseuille_PertU_Only "zero" "prob.pert_delta_u=2.0 prob.pert_delta_v=0.0")
  # The surface layer takes the wind relative to erf.most.surface_current
  add_test_surface_current_galilean(ABL_MOST_SurfaceCurrentGalilean ABL_MOST)
endif()

# Tagging on fields (#5036): Tests/check_tagging_conditions.py recomputes the cells a refinement
# indicator should tag and requires the level 1 grids of the tagged run, on ERF_TEST_NRANKS ranks,
# to cover exactly those. The deck sets no error buffer and a grid efficiency of 1, so the grids
# are the tags. FIELDS_RUN_OPTIONS, when not empty, first runs the deck with them and the fields are
# read from that run's plt00000; otherwise they are read from the tagged run's PLTFILE.
# CHECK_ARGS are the checker's --cond, --combine and --box arguments.
function(add_test_tagging TEST_NAME FIELDS_RUN_OPTIONS TAG_RUN_OPTIONS PLTFILE CHECK_ARGS)
    set(TEST_FILES_DIR Tagging_Conditions)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_deck "${CURRENT_TEST_BINARY_DIR}/Tagging_Conditions.i")
    set(_fields "${CURRENT_TEST_BINARY_DIR}/tagged${PLTFILE}")
    set(_pre "")
    if(NOT "${FIELDS_RUN_OPTIONS}" STREQUAL "")
        set(_fields "${CURRENT_TEST_BINARY_DIR}/fields00000")
        set(_pre "${MPI_COMMANDS} ${TEST_EXE} ${_deck} erf.plot_file_1=fields ${FIELDS_RUN_OPTIONS} > ${CURRENT_TEST_BINARY_DIR}/fields.log 2>&1 && ")
    endif()
    add_test(${TEST_NAME} sh -c
      "${_pre}${MPI_COMMANDS} ${TEST_EXE} ${_deck} erf.plot_file_1=tagged amrex.call_addr2line=0 ${TAG_RUN_OPTIONS} > ${CURRENT_TEST_BINARY_DIR}/tagged.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_tagging_conditions.py ${_fields} ${CURRENT_TEST_BINARY_DIR}/tagged${PLTFILE} ${CHECK_ARGS}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/fields.log;${CURRENT_TEST_BINARY_DIR}/tagged.log")
endfunction(add_test_tagging)

if(NOT WIN32 AND ERF_TEST_PYTHON)
  # Two conditions on the cold bubble of the density current, theta <= 290 and a density
  # threshold, restricted to a box that cuts the tagged region: all must hold (combine = and,
  # 100 cells), or any one (combine = or, 1968 cells). The fields come from a run without
  # refinement, since the tagged run's level 0 is averaged down from level 1
  set(_tag_conditions "amr.max_level=1 erf.refinement_indicators=crit 'erf.crit.conditions=cold dense' erf.crit.cold.field_name=theta erf.crit.cold.value_less=290 erf.crit.dense.field_name=density")
  add_test_tagging(Tagging_Conditions_And "amr.max_level=0"
      "${_tag_conditions} erf.crit.dense.value_greater=0.95 'erf.crit.in_box_lo=0 0 1000' 'erf.crit.in_box_hi=6000 100 4000'"
      "00000" "--cond theta le 290 --cond density ge 0.95 --combine and --box 0 6000 0 100 1000 4000")
  add_test_tagging(Tagging_Conditions_Or "amr.max_level=0"
      "${_tag_conditions} erf.crit.combine=or erf.crit.dense.value_greater=1.0 'erf.crit.in_box_lo=-4000 0 400' 'erf.crit.in_box_hi=6000 100 4000'"
      "00000" "--cond theta le 290 --cond density ge 1.0 --combine or --box -4000 6000 0 100 400 4000")
  # A box that tags everywhere it reaches, moved in two intervals: +400 m/s in x for t in [0, 2]
  # and -200 m/s for t in [3, 5], so from the regrid at t = 6 on it lies 400 m from where it
  # started. Before the fix only the first interval was applied, and it lay 800 m away
  add_test_tagging(Tagging_MovingBox_TwoIntervals ""
      "max_step=7 erf.regrid_int=1 erf.plot_int_1=7 amr.max_level=1 erf.refinement_indicators=crit erf.crit.field_name=density erf.crit.value_greater=0 'erf.crit.in_box_lo=-2000 0' 'erf.crit.in_box_hi=2000 100' 'erf.crit.move_start_time=0 3' 'erf.crit.move_stop_time=2 5' 'erf.crit.move_speed_x=400 -200' 'erf.crit.move_speed_y=0 0'"
      "00007" "--cond density ge 0 --box -1600 2400 0 100")
  # adjacent_difference_greater on theta, which is computed only on the cells of the level: with
  # amr.max_grid_size = 16 level 0 is split in x and z, and the bubble crosses the box faces at
  # x = 0. A cell on a box face must be compared with the neighboring box's cell, a cell on a
  # non-periodic domain face with nothing beyond it, and in y with its periodic image.  Before
  # #5222 every box face and domain face was tagged, against the zeroed ghost cells (#5183)
  add_test_tagging(Tagging_AdjacentDifference_Theta "amr.max_level=0"
      "amr.max_level=1 amr.max_grid_size=16 erf.refinement_indicators=crit erf.crit.field_name=theta erf.crit.adjacent_difference_greater=1.0"
      "00000" "--cond theta adj 1.0 --periodic 0 1 0")
  # The same on density, whose ghost cells hold the FillPatched state; this deck's boundary
  # conditions repeat the cell next to the boundary, so the expected tags are the same as for a
  # field computed only on the cells of the level
  add_test_tagging(Tagging_AdjacentDifference_Density "amr.max_level=0"
      "amr.max_level=1 amr.max_grid_size=16 erf.refinement_indicators=crit erf.crit.field_name=density erf.crit.adjacent_difference_greater=0.02"
      "00000" "--cond density adj 0.02 --periodic 0 1 0")
endif()
add_test_r(Terrain2Lev_STF_interp           ""  "erf_exec" "plt00010")
add_test_r(Terrain2Lev_STF_transform         ""  "erf_exec" "plt00010")
add_test_r(Terrain2Lev_CfZFaceOmega          ""  "erf_exec" "plt00010")
add_test_r(RayleighDamping                   ""  "erf_exec" "plt00100")
add_test_r(ScalarAdvectionUniformU           ""  "erf_exec" "plt00020")

# erf.advance_atmosphere = false: the state of the atmosphere is held while the time advances.
# The held run takes 4 steps of 1 s where the deck's CFL limit is about 1e-3 s; the plotfile
# at step 4 must equal the one at step 0 exactly, the log must show TIME = 4 with DT = 1, a
# control run with the atmosphere advancing must change the state, a held run restarted
# from the control's checkpoint must end with the checkpoint's state, and a run restarted from
# the held run's checkpoint with the atmosphere advancing must check erf.fixed_dt again
# (RunHeldAtmosphere.cmake).
function(add_test_held_atmosphere TEST_NAME TEST_FILES_DIR STEPS FIXED_DT EXPECTED_END)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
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
        "-DSTEPS=${STEPS}"
        "-DFIXED_DT=${FIXED_DT}"
        "-DEXPECTED_END=${EXPECTED_END}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunHeldAtmosphere.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 900
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/held/simulation.log;${CURRENT_TEST_BINARY_DIR}/held/fcompare.log;${CURRENT_TEST_BINARY_DIR}/control/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/back/simulation.log")
endfunction(add_test_held_atmosphere)
add_test_held_atmosphere(HeldAtmosphere_ScalarAdvection ScalarAdvectionUniformU 4 1.0 "TIME = 4 DT = 1")
add_test_abort(HeldAtmosphere_NeedsFixedDt ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU
               ScalarAdvectionUniformU.i
               "erf.advance_atmosphere = false needs erf.fixed_dt"
               "erf.advance_atmosphere=false")
add_test_abort(HeldAtmosphere_NeedsOneLevel ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU
               ScalarAdvectionUniformU.i
               "erf.advance_atmosphere = false needs amr.max_level = 0"
               "erf.advance_atmosphere=false erf.fixed_dt=1.0 amr.max_level=1")
# a moving mesh: its heights are advanced in the step that does not run
add_test_abort(HeldAtmosphere_NoMovingMesh ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarDiffusion_Reflux
               ScalarDiffusion_Reflux.i
               "erf.advance_atmosphere = false cannot be combined with erf.terrain_type = MovingFittedMesh"
               "amr.max_level=0 erf.terrain_type=MovingFittedMesh prob.custom_terrain_type=MovingSineWave prob.Ampl=0 erf.molec_diff_type=None erf.fixed_dt=0.01 erf.advance_atmosphere=false")
add_test_r(ScalarAdvectionShearedU           ""  "erf_exec" "plt00080")
add_test_r(ScalarAdvDiff_order2              ""  "erf_exec" "plt00020")
add_test_r(ScalarAdvDiff_order3              ""  "erf_exec" "plt00020")
add_test_r(ScalarAdvDiff_order4              ""  "erf_exec" "plt00020")
add_test_r(ScalarAdvDiff_order5              ""  "erf_exec" "plt00020")
add_test_r(ScalarAdvDiff_order6              ""  "erf_exec" "plt00020")
add_test_r(ScalarAdvDiff_weno3               ""  "erf_exec" "plt00020")
add_test_d(ScalarAdvDiff_weno3z              ""  "erf_exec" "plt00020")
add_test_r(ScalarAdvDiff_weno5               ""  "erf_exec" "plt00020")
add_test_d(ScalarAdvDiff_weno5z              ""  "erf_exec" "plt00020")
add_test_r(ScalarAdvDiff_wenomzq3            ""  "erf_exec" "plt00020")
add_test_r(ScalarDiffusionGaussian           ""  "erf_exec" "plt00020")
add_test_r(ScalarDiffusionSine               ""  "erf_exec" "plt00020")
add_test_r(TaylorGreenAdvecting              ""  "erf_exec" "plt00010")
add_test_r(TaylorGreenAdvectingDiffusing     ""  "erf_exec" "plt00010")
add_test_r(MSF_NoSub_IsentropicVortexAdv     ""  "erf_exec" "plt00010")
add_test_r(MSF_Sub_IsentropicVortexAdv       ""  "erf_exec" "plt00010")
#add_test_r(FlowInABox                       ""  "erf_exec" "plt00010" RUNTIME_OPTIONS "erf.vert_implicit=false ")
add_test_r(ABL_MOST                          ""  "erf_exec" "plt00010")
add_test_r(ABL_MOST_IMP_DIFF                 ""  "erf_exec" "plt00010")
add_test_r(ABL_MOST_IMP_DIFF_WOA             ""  "erf_exec" "plt00010")
add_test_r(ABL_MOST_IMP_DIFF_WOA_HSE         ""  "erf_exec" "plt00010")
add_test_r(ABL_MOST_IMP_DIFF_TKE
    ""
    "erf_exec"
    "plt00010"
    FCOMPARE_ATOL "4.0e-10")
# ABL_MOST_IMP_DIFF_TKE with a stable prescribed flux (-0.02 K m/s) and the QNSE stable-side
# similarity functions (erf.most.stable_functions = qnse): the prescribed-flux kernel, the MYNN25
# surface gradients and the surface TKE production all take the QNSE functions. The sounding is
# stable aloft (theta rises 3 K/km) rather than neutral: with theta uniform, the dthetav/dz that
# MYNN25's buoyancy length scale tests (dthetavdz > 0, then N = sqrt(g/theta0 dthetav/dz)) is
# roundoff, and KE then differed between Linux and macOS by about 1e-9. The gold was generated on
# Linux (GCC); the test guards the wiring against regressions, and the correctness of the
# functions, the fold and the kernel's solution is pinned to closed forms and an independent
# bisection in Tests/Unit/BoundaryConditions/ERF_GTestMOSTStableFunctions.cpp
add_test_r(ABL_MOST_QNSE_StableFlux     ""  "erf_exec" "plt00010")
# ABL_MOST_IMP_DIFF_TKE with erf.implicit_before_substep = false: the vertical implicit solves of
# theta and momentum (ERF_ImplicitPre.H) run after the last acoustic substep of each stage
add_test_r(ABL_MOST_IMP_DIFF_PostSubstep     ""  "erf_exec" "plt00010")
if(ERF_ENABLE_FFT)
    add_test_r(ABL_MOST_Cloudchamber         ""  "erf_exec" "plt00010")
endif()
add_test_r(ABL_MOST_SFC                      ""  "erf_exec" "plt00010")
add_test_r(ABL_MOST_SST                      ""  "erf_exec" "plt00010")
add_test_r(ABL_MYNN_PBL                      ""  "erf_exec" "plt00100" INPUT_SOUNDING "input_sounding_GABLS1")
# RunTilingParity.cmake calls mpiexec and fcompare through execute_process,
# which neither drops an empty MPIEXEC nor expands the Windows exe globs.
if(ERF_ENABLE_MPI AND NOT WIN32)
  # Immersed LES on two levels with the surface on a coarse mid-plane and a theta gradient: with
  # erf.if_average_down = fluid_mass every covered coarse cell is the fluid-mass-weighted average
  # of the fine cells over it; the plain average (the default) mixes the solid fine cell in,
  # 0.10 K off here, and must fail the same check.
  add_test_immersed_average_down(ImmersedLES2LevAverageDown ImmersedLES2LevAverageDown 0.001 OFF "")
  add_test_immersed_average_down(ImmersedLES2LevAverageDown_Plain ImmersedLES2LevAverageDown 0.001 ON
                                 "erf.if_average_down=plain")
  # Immersed LES on two levels, a patch whose lateral coarse/fine faces cross the surface, theta
  # uniform and no heat entering (erf-model/ERF#4920): with the implicit projection
  # (erf.if_implicit_projection) the fluid-mean theta must hold within 1e-6 K; the explicit
  # freeze of the solid after the projection leaves the partial cells at the patch edges a
  # divergence (0.04 K in 20 steps on one build) and must fail the same check. The third leg runs
  # the log-law coarse/fine fill and a mismatch threshold the surface crosses: the mean must hold
  # and the start-up warning must be printed.
  # The implicit projection is solved with FFT-preconditioned GMRES in a build with FFT and with
  # multigrid in a build without (erf-model/ERF#4887), so these legs run in both.
  set(if_hb_fft_option "")
  if(NOT ERF_ENABLE_FFT)
    set(if_hb_fft_option "erf.use_fft=false")   # the building deck asks for FFT
  endif()
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF "" multilevel)
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_Freeze ImmersedLES2LevHeatBalance 300.0 1.0e-6 ON OFF
                                    "erf.if_implicit_projection=false" multilevel)
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_LogLaw ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF ON
                                    "erf.cf_loglaw_fill=true erf.if_cf_mismatch_warning=0.4" multilevel)
  # The same case with a second tag box, so the refined region is an L in the x-z plane and not a
  # rectangle: the FFT preconditioner does not apply and the implicit projection is solved with
  # multigrid in every build (erf-model/ERF#4887). Measured: 4e-7 K implicit, 0.05 K with the freeze.
  set(if_hb_lshape "erf.refinement_indicators='box1 box2' erf.box2.max_level=1 erf.box2.in_box_lo_indices_crse='8 0 0' erf.box2.in_box_hi_indices_crse='13 7 7' amr.grid_eff=1.0 amr.n_error_buf=0")
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_LShape ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                    "${if_hb_lshape}" multilevel)
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_LShape_Freeze ImmersedLES2LevHeatBalance 300.0 1.0e-6 ON OFF
                                    "${if_hb_lshape} erf.if_implicit_projection=false" multilevel)
  # The L-shaped region with cells four times wider than tall (80 levels of 5 m): the multigrid
  # coarsens each direction on its own, as the projection without the drag does
  # (erf-model/ERF#5064); with every direction coarsened together it diverges and the run stops.
  # Measured: 8e-8 K, at most 7 iterations.
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_LShape_Aniso ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                    "${if_hb_lshape} amr.n_cell='16 8 80' erf.box1.in_box_hi_indices_crse='11 7 19' erf.box2.in_box_hi_indices_crse='13 7 31'" multilevel)
  # The same case on a stretched mesh (ratio 1.05 from 20 m): the implicit projection is solved with
  # the multigrid of the terrain Poisson solver, sigma in its face area factors (erf-model/ERF#4887).
  # Measured: 1.5e-8 K implicit, 0.010 K with the freeze, whose hybrid FFT solve needs a build
  # with FFT.
  set(if_hb_stretched "erf.grid_stretching_ratio=1.05 erf.initial_dz=20.0")
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_Stretched ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                    "${if_hb_stretched}" multilevel)
  if(ERF_ENABLE_FFT)
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_Stretched_Freeze ImmersedLES2LevHeatBalance 300.0 1.0e-6 ON OFF
                                      "${if_hb_stretched} erf.if_implicit_projection=false" multilevel)
  endif()
  # A slab one cell wide in y, so the multigrid of the implicit projection hides y on level 0: its
  # face coefficients there are zero, or the V-cycle diverges and the run stops (MLABecLaplacian
  # keeps the faces of a hidden direction in its stencil). Measured: 4e-8 K.
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_Slab ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                    "amr.n_cell='16 1 20' geometry.prob_hi='320 20 400' amr.blocking_factor=1 erf.box1.in_box_hi_indices_crse='11 0 4'" multilevel)
  # The L-shaped region on the stretched mesh: the terrain Poisson multigrid needs a rectangle, so
  # the refined level is solved with solve_with_flat_mlmg (erf-model/ERF#5332), sigma in the face
  # coefficients it takes from the area factors. Measured: -3.4e-7 K implicit, 0.014 K with the
  # freeze, whose coarse level uses the hybrid FFT solve.
  add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_LShape_Stretched ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                    "${if_hb_lshape} ${if_hb_stretched}" multilevel)
  if(ERF_ENABLE_FFT)
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_LShape_Stretched_Freeze ImmersedLES2LevHeatBalance 300.0 1.0e-6 ON OFF
                                      "${if_hb_lshape} ${if_hb_stretched} erf.if_implicit_projection=false" multilevel)
  endif()
  # Immersed-forcing building (a box whose walls and roof are half-solid cells), one level in four
  # unequal boxes, theta uniform and no heat entering (erf-model/ERF#4887): with the implicit
  # projection the fluid-mean theta must hold within 1e-6 K (4e-10 K measured), with and without the
  # snap of the partial cells; the explicit treatment (the faces between two solid cells zeroed
  # after the projection) leaves the partial cells at the walls and roof a divergence (0.012 K
  # measured) and must fail the same check.
  add_test_immersed_cf_heat_balance(ImmersedBuildingHeatBalance ImmersedBuildingHeatBalance 300.0 1.0e-6 OFF OFF
                                    "${if_hb_fft_option}" "")
  add_test_immersed_cf_heat_balance(ImmersedBuildingHeatBalance_Snap ImmersedBuildingHeatBalance 300.0 1.0e-6 OFF OFF
                                    "erf.if_snap_partial_cells=true ${if_hb_fft_option}" "")
  add_test_immersed_cf_heat_balance(ImmersedBuildingHeatBalance_Freeze ImmersedBuildingHeatBalance 300.0 1.0e-6 ON OFF
                                    "erf.if_implicit_projection=false ${if_hb_fft_option}" "")
  # The building with map factors that vary in x and y (erf.test_mapfactor_amp, 1 +- 0.1): both
  # treatments are solved with the multigrid of the terrain Poisson solver, the implicit one with
  # sigma in its face area factors (erf-model/ERF#4887). Measured: 6e-9 K implicit, -0.022 K with the
  # explicit treatment.
  set(if_hb_mapfac "erf.test_mapfactor_amp=0.1 ${if_hb_fft_option}")
  add_test_immersed_cf_heat_balance(ImmersedBuildingHeatBalance_MapFactor ImmersedBuildingHeatBalance 300.0 1.0e-6 OFF OFF
                                    "${if_hb_mapfac}" "")
  add_test_immersed_cf_heat_balance(ImmersedBuildingHeatBalance_MapFactor_Freeze ImmersedBuildingHeatBalance 300.0 1.0e-6 ON OFF
                                    "${if_hb_mapfac} erf.if_implicit_projection=false" "")
  # A refined level with map factors that vary in x and y on level 0 (erf.test_mapfactor_amp, the
  # fine level interpolates them): each level is projected with the multigrid of the terrain
  # Poisson solver, sigma in its face area factors (erf-model/ERF#4887; refused on a refined level
  # before). Measured: 4e-9 K implicit and 0.032 K with the freeze; the L-shaped region -3e-7 K;
  # the stretched mesh 9e-9 K; two fine regions that meet across the periodic boundary in x
  # (solved as one region with solve_with_flat_mlmg) 2e-8 K, and 0.032 K with the freeze.
  set(if_hb_2lev_mapfac "erf.test_mapfactor_amp=0.1")
  set(if_hb_wrap "erf.refinement_indicators='box1 box2' erf.box1.in_box_lo_indices_crse='0 0 0' erf.box1.in_box_hi_indices_crse='3 7 4' erf.box2.max_level=1 erf.box2.in_box_lo_indices_crse='12 0 0' erf.box2.in_box_hi_indices_crse='15 7 4' amr.grid_eff=1.0 amr.n_error_buf=0")
  # Double precision only: in single precision the round-off of the mean of theta = 300 K is
  # 1e-5 K, above the tolerance.
  if(ERF_PRECISION STREQUAL "DOUBLE")
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_MapFactor ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                      "${if_hb_2lev_mapfac}" multilevel)
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_MapFactor_Freeze ImmersedLES2LevHeatBalance 300.0 1.0e-6 ON OFF
                                      "${if_hb_2lev_mapfac} erf.if_implicit_projection=false" multilevel)
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_LShape_MapFactor ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                      "${if_hb_lshape} ${if_hb_2lev_mapfac}" multilevel)
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_Stretched_MapFactor ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                      "${if_hb_stretched} ${if_hb_2lev_mapfac}" multilevel)
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_Wrap_MapFactor ImmersedLES2LevHeatBalance 300.0 1.0e-6 OFF OFF
                                      "${if_hb_wrap} ${if_hb_2lev_mapfac}" multilevel)
    add_test_immersed_cf_heat_balance(ImmersedLES2LevHeatBalance_Wrap_MapFactor_Freeze ImmersedLES2LevHeatBalance 300.0 1.0e-6 ON OFF
                                      "${if_hb_wrap} ${if_hb_2lev_mapfac} erf.if_implicit_projection=false" multilevel)
  endif()
  # A pseudo-incompressible level with the drag in the projection (erf-model/ERF#4887; refused
  # before): the projection acts on beta (rho u) and solves div(sigma beta grad phi), so
  # rho theta must stay at rho0 theta0 next to the solid. The mean theta of the checker above
  # does not see the difference on such a level, so these legs read the PI DRIFT the run prints,
  # max |rho theta - rho0 theta0| / (rho0 theta0); a _Freeze leg must not stay below its limit.
  # Measured after 20 steps (the value with the freeze in brackets).
  # Building, one level: 6e-11 (4e-2); with a stratified sounding and no LES closure, so that
  # beta varies with height, 1e-8 (3e-2), and 1e-8 with map factors too. That 1e-8 is a quarter
  # at half the time step and half without the scalar drag of the solid (erf.if_Cd_scalar), and
  # does not change with the tolerance of the solve.
  # Terrain, two levels, one-way: 8e-12; the L-shaped region 1e-9; two regions that meet across
  # the periodic boundary 2e-11 (1e-3); level 0 anelastic under a pseudo-incompressible level 1
  # 1e-8. Two-way: 3e-8 (1e-3), and 3e-8 with map factors; there the reflux and the average-down
  # leave a drift of their own (5e-8 in the same case without immersed forcing).
  # Double precision only, as the other drift tests.
  if(ERF_PRECISION STREQUAL "DOUBLE")
    set(if_pi "erf.compressibility_type=PseudoIncompressible erf.sum_interval=1")
    set(if_pi_strat "${if_pi} erf.input_sounding_file=input_sounding_stratified erf.les_type=None")
    add_test_pi_drift(ImmersedBuildingHeatBalance_PseudoIncompressible ImmersedBuildingHeatBalance -8
        OPTIONS "${if_pi} ${if_hb_fft_option}" LABELS "immersed")
    add_test_pi_drift(ImmersedBuildingHeatBalance_PseudoIncompressible_Freeze ImmersedBuildingHeatBalance -3
        OPTIONS "${if_pi} ${if_hb_fft_option} erf.if_implicit_projection=false" LABELS "immersed" EXPECT_ABOVE)
    add_test_pi_drift(ImmersedBuildingHeatBalance_PseudoIncompressible_Stratified ImmersedBuildingHeatBalance -6
        OPTIONS "${if_pi_strat} ${if_hb_fft_option}" LABELS "immersed")
    add_test_pi_drift(ImmersedBuildingHeatBalance_PseudoIncompressible_Stratified_Freeze ImmersedBuildingHeatBalance -3
        OPTIONS "${if_pi_strat} ${if_hb_fft_option} erf.if_implicit_projection=false" LABELS "immersed" EXPECT_ABOVE)
    add_test_pi_drift(ImmersedBuildingHeatBalance_PseudoIncompressible_Stratified_MapFactor ImmersedBuildingHeatBalance -6
        OPTIONS "${if_pi_strat} ${if_hb_mapfac}" LABELS "immersed")
    set(if_pi_2lev_labels "immersed;multilevel")
    add_test_pi_drift(ImmersedLES2LevHeatBalance_PseudoIncompressible_OneWay ImmersedLES2LevHeatBalance -9
        OPTIONS "${if_pi} erf.coupling_type=OneWay" LABELS "${if_pi_2lev_labels}")
    add_test_pi_drift(ImmersedLES2LevHeatBalance_PseudoIncompressible_LShape_OneWay ImmersedLES2LevHeatBalance -7
        OPTIONS "${if_pi} ${if_hb_lshape} erf.coupling_type=OneWay" LABELS "${if_pi_2lev_labels}")
    add_test_pi_drift(ImmersedLES2LevHeatBalance_PseudoIncompressible_Wrap_OneWay ImmersedLES2LevHeatBalance -9
        OPTIONS "${if_pi} ${if_hb_wrap} erf.coupling_type=OneWay" LABELS "${if_pi_2lev_labels}")
    add_test_pi_drift(ImmersedLES2LevHeatBalance_PseudoIncompressible_Wrap_OneWay_Freeze ImmersedLES2LevHeatBalance -4
        OPTIONS "${if_pi} ${if_hb_wrap} erf.coupling_type=OneWay erf.if_implicit_projection=false" LABELS "${if_pi_2lev_labels}" EXPECT_ABOVE)
    add_test_pi_drift(ImmersedLES2LevHeatBalance_AnelasticPseudoIncompressible_OneWay ImmersedLES2LevHeatBalance -7
        OPTIONS "erf.compressibility_type='Anelastic PseudoIncompressible' erf.sum_interval=1 erf.coupling_type=OneWay" LABELS "${if_pi_2lev_labels}")
    add_test_pi_drift(ImmersedLES2LevHeatBalance_PseudoIncompressible ImmersedLES2LevHeatBalance -6
        OPTIONS "${if_pi}" LABELS "${if_pi_2lev_labels}")
    add_test_pi_drift(ImmersedLES2LevHeatBalance_PseudoIncompressible_Freeze ImmersedLES2LevHeatBalance -4
        OPTIONS "${if_pi} erf.if_implicit_projection=false" LABELS "${if_pi_2lev_labels}" EXPECT_ABOVE)
    add_test_pi_drift(ImmersedLES2LevHeatBalance_PseudoIncompressible_MapFactor ImmersedLES2LevHeatBalance -6
        OPTIONS "${if_pi} ${if_hb_2lev_mapfac}" LABELS "${if_pi_2lev_labels}")
  endif()
  # Thin immersed bodies are projected without the drag coefficient, so the option is refused
  # with them when the inputs are read (found in the audit after erf-model/ERF#5324)
  if(ERF_ENABLE_MPI AND NOT WIN32)
    add_test_abort(ImmersedBuildingHeatBalance_NoThinBodies ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ImmersedBuildingHeatBalance
                   ImmersedBuildingHeatBalance.i
                   "erf.if_implicit_projection is not supported with thin immersed bodies"
                   "${if_hb_fft_option} 'erf.zero_xflux_faces=(4,4,10)'")
  endif()
  if(ERF_ENABLE_FFT)
    # Neutral ABL with the k-eqn RANS over an immersed plane on a cell face, two solid rows below it,
    # against the same ABL on flat ground (erf-model/ERF#4134): with the fraction-stress wall law the
    # profiles over the lowest 500 m must agree within 1 % (measured: wind 0.02 %, TKE 0.2 %); the legacy law leaves
    # the fluid cell on the solid unforced (wind 18 % off, TKE 5x) and measures the wall distance from the domain bottom, and
    # must fail the same check (that leg also has no wall TKE pin, since erf.if_wall_tke belongs to the new law).
    add_test_immersed_flat_equivalence(ImmersedForm7Equivalence ImmersedForm7Equivalence 2 0.01 25 OFF "" "")
    add_test_immersed_flat_equivalence(ImmersedForm7Equivalence_Legacy ImmersedForm7Equivalence 2 0.01 25 ON
                                       "erf.if_wall_form=legacy erf.if_wall_tke=false" "")
    # The same pair with a moisture model (MoistNoCondensation) and dry solid rows: the wall face is
    # closed to the moisture species in the explicit and the implicit vertical diffusion, so the qv
    # profile over the plane matches flat ground too (a wall face open to moisture dries the wall
    # cell by tens of percent within the 100 steps). One leg per diffusion path.
    add_test_immersed_flat_equivalence(ImmersedForm7MoistEquivalence ImmersedForm7MoistEquivalence 2 0.01 25 OFF ""
                                       "erf.implicit_moisture_diffusion=false")
    add_test_immersed_flat_equivalence(ImmersedForm7MoistEquivalence_Implicit ImmersedForm7MoistEquivalence 2 0.01 25 OFF ""
                                       "erf.implicit_moisture_diffusion=true")
    # The same pair over a heated, evaporating surface (a kinematic heat flux of 0.02 K m/s and a
    # moisture flux of 1e-4 kg/kg m/s, about 24 and 300 W/m2, on both; the plane's through erf.if_surf_temp_flux and
    # erf.if_surf_moist_flux) with the moist TKE buoyancy of the k-eqn closure
    # (erf.rans_moist_buoyancy): the wall moisture flux -u* q*, the Obukhov length from theta_v* and
    # the moist buoyancy on the wall face must reproduce flat ground, one leg per diffusion path.
    # The _NoMoistFlux leg drops the plane's moisture flux and must fail the check (the checker sees
    # the surface moisture); the _DryBuoyancy leg drops the plane's moist buoyancy and must fail it.
    add_test_immersed_flat_equivalence(ImmersedForm7MoistFluxEquivalence ImmersedForm7MoistFluxEquivalence 2 0.01 25 OFF ""
                                       "erf.implicit_moisture_diffusion=false")
    add_test_immersed_flat_equivalence(ImmersedForm7MoistFluxEquivalence_Implicit ImmersedForm7MoistFluxEquivalence 2 0.01 25 OFF ""
                                       "erf.implicit_moisture_diffusion=true")
    add_test_immersed_flat_equivalence(ImmersedForm7MoistFluxEquivalence_NoMoistFlux ImmersedForm7MoistFluxEquivalence 2 0.01 25 ON
                                       "erf.if_surf_moist_flux=0" "")
    add_test_immersed_flat_equivalence(ImmersedForm7MoistFluxEquivalence_DryBuoyancy ImmersedForm7MoistFluxEquivalence 2 0.01 25 ON
                                       "erf.rans_moist_buoyancy=false" "")
    # A given surface temperature and surface mixing ratio (erf.most.pot_surf_temp and
    # erf.most.surf_moist on flat ground, erf.if_init_surf_temp and erf.if_surf_moist on the plane):
    # q* from the surface value with the stability functions of the virtual Obukhov length, the
    # wall moisture source a decay toward the surface value (the air holds half the surface's 8 g/kg,
    # so the plane without its surface mixing ratio, _NoSurfMoist, must fail the check)
    add_test_immersed_flat_equivalence(ImmersedForm7MoistSurfEquivalence ImmersedForm7MoistSurfEquivalence 2 0.01 25 OFF "" "")
    add_test_immersed_flat_equivalence(ImmersedForm7MoistSurfEquivalence_NoSurfMoist ImmersedForm7MoistSurfEquivalence 2 0.01 25 ON
                                       "erf.if_surf_moist=-1" "")
  endif()
  # Box, rank and tiling parity of the other closures: one box on one rank without tiling
  # against four boxes on two ranks with 8 x 8 tiles (Tests/test_files/Closure_BoxParity).
  set(_cbp_ref   "amr.max_grid_size_x=32 amr.max_grid_size_y=32 fabarray.mfiter_tile_size=1024 1024 1024")
  set(_cbp_split "fabarray.mfiter_tile_size=8 8 1024")
  set(_cbp_dir   "${CMAKE_CURRENT_BINARY_DIR}/test_files")
  set(_cbp_ke    "erf.plot_vars_1=density x_velocity y_velocity z_velocity theta KE Kmv Khv")
  foreach(_cbp IN ITEMS
      # erf.vert_implicit defaults to true, so the explicit half of the pair is the one that
      # has to be named: without erf.vert_implicit=false the two Deardorff entries are the
      # same run twice.
      "Deardorff_Explicit|erf.les_type=Deardorff erf.vert_implicit=false|sounding_dry"
      "kEqn_PBLHCap|erf.rans_type=kEqn erf.theta_ref=300 erf.most.pblh_calc=MYNN25 erf.rans_lscale_from_pblh=true|sounding_dry"
      "MYNN25|erf.pbl_type=MYNN25 erf.most.pblh_calc=MYNN25|sounding_dry"
      "MYNNEDMF|erf.pbl_type=MYNNEDMF erf.most.pblh_calc=MYNN25|sounding_dry"
      # The scheme's own column solve (mass-flux transport included) updating the state,
      # and its own PBL height feeding the w* correction of the surface fluxes
      "MYNNEDMF_Tendency|erf.pbl_type=MYNNEDMF erf.mynnedmf.coupling=tendency erf.most.pblh_calc=MYNNEDMF erf.most.include_wstar=true|sounding_dry"
      "MYJ|erf.pbl_type=MYJ erf.most.pblh_calc=MYNN25|sounding_dry"
      "NativeSHOC|erf.pbl_type=NATIVE_SHOC|sounding_dry"
      # sounding_moist is supersaturated below 150 m on purpose: over the 10 steps of a parity
      # run that is what makes Kessler condense, autoconvert and sediment, so qc and qp are
      # compared as varying fields rather than as zero against zero.  Sedimentation in
      # particular sets its substep count from a ParReduce over the whole MultiFab, which is
      # exactly the kind of global quantity a decomposition can get wrong.
      "Kessler_Smagorinsky|erf.les_type=Smagorinsky erf.Cs=0.1 erf.moisture_model=Kessler erf.plot_vars_1=density x_velocity y_velocity z_velocity theta qv qc qp Kmv|sounding_moist"
      # 32 levels starting at 19.503737114205 m and growing by 1.03 sum to the deck's
      # prob_extent[2] = 1024 m, so the stretched mesh reaches the top of the domain and the
      # geometry-derived quantities (Rayleigh damping, MOST reference height) agree with the
      # levels.  erf.initial_dz=20 overshoots to 1050.1 m and ERF prints a mismatch note.
      "Stretched_Smagorinsky|erf.les_type=Smagorinsky erf.Cs=0.1 erf.grid_stretching_ratio=1.03 erf.initial_dz=19.503737114205|sounding_dry"
      "Deardorff_Implicit|erf.les_type=Deardorff|sounding_dry")
    string(REPLACE "|" ";" _cbp_fields "${_cbp}")
    list(GET _cbp_fields 0 _cbp_name)
    list(GET _cbp_fields 1 _cbp_opts)
    list(GET _cbp_fields 2 _cbp_snd)
    set(_cbp_test "Closure_BoxParity_${_cbp_name}")
    add_test_box_parity(${_cbp_test} Closure_BoxParity "plt00010"
        COMMON_OPTIONS "${_cbp_ke} ${_cbp_opts} erf.input_sounding_file=${_cbp_dir}/${_cbp_test}/${_cbp_snd}"
        REFERENCE_OPTIONS "${_cbp_ref}"
        SPLIT_OPTIONS "${_cbp_split}"
        FCOMPARE_RTOL "1.0e-9")
  endforeach()
  if(ERF_ENABLE_FFT)
    # The anelastic MidPoint integrator; its MLMG projection does not converge on this deck,
    # so the FFT solver is used and the tests need the FFT build.  The slow scalars (k, qv)
    # are advected with the projected momentum, which used to be copied tile by tile.
    add_test_box_parity(Closure_BoxParity_Anelastic_Kessler Closure_BoxParity "plt00010"
        COMMON_OPTIONS "erf.plot_vars_1=density x_velocity y_velocity z_velocity theta qv qc qp Kmv erf.compressibility_type=Anelastic erf.timestepping_type=MidPoint erf.use_fft=true erf.les_type=Smagorinsky erf.Cs=0.1 erf.moisture_model=Kessler erf.input_sounding_file=${_cbp_dir}/Closure_BoxParity_Anelastic_Kessler/sounding_moist"
        REFERENCE_OPTIONS "${_cbp_ref}"
        SPLIT_OPTIONS "${_cbp_split}"
        FCOMPARE_RTOL "1.0e-9")
    add_test_box_parity(Closure_BoxParity_Anelastic_Deardorff Closure_BoxParity "plt00010"
        COMMON_OPTIONS "${_cbp_ke} erf.compressibility_type=Anelastic erf.timestepping_type=MidPoint erf.use_fft=true erf.les_type=Deardorff erf.input_sounding_file=${_cbp_dir}/Closure_BoxParity_Anelastic_Deardorff/sounding_dry"
        REFERENCE_OPTIONS "${_cbp_ref}"
        SPLIT_OPTIONS "${_cbp_split}"
        FCOMPARE_RTOL "1.0e-9")
  endif()

  # pblh (2D) and Lturb (3D) are the per-tile PBL height copied out of the
  # scheme; the deck is set up so they differ from column to column.
  add_test_tiling_parity(ABL_MRF_Tiling      ABL_MRF_Tiling "00010" "00010"
      VARYING_3D "Lturb Kmv" VARYING_2D "pblh u_star")
  # YSU through its deprecated input names (erf.pbl_type = YSUNew, erf.most.pblh_calc =
  # YSUNew), which are kept as aliases of YSU
  add_test_tiling_parity(ABL_YSUNew_Tiling   ABL_MRF_Tiling "00010" "00010"
      RUNTIME_OPTIONS "erf.pbl_type=YSUNew erf.most.pblh_calc=YSUNew"
      VARYING_3D "Lturb Kmv" VARYING_2D "pblh u_star")
  # YSU over a cooled surface, for the stable branch of its profile. A stronger
  # cooling than -0.02 with the 5 m/s wind passes the stable fold of the
  # prescribed-flux MOST problem, where the surface layer then applies a weaker
  # flux than prescribed (see "Limits on the similarity solution" in SurfaceLayer.rst).
  add_test_tiling_parity(ABL_YSU_Tiling      ABL_MRF_Tiling "00010" "00010"
      RUNTIME_OPTIONS "erf.pbl_type=YSU erf.most.pblh_calc=YSU erf.most.surf_temp_flux=-0.02"
      VARYING_3D "Lturb Kmv" VARYING_2D "pblh u_star")
  # MYNN25 carries a prognostic TKE, and its source terms read the stage state with a
  # VERTICAL stencil: AddTurbKESources forms d(theta_v)/dz from k-1 and k+1 while
  # erf_slow_rhs_post writes that same state (new_cons = cur_cons) later in the same
  # MFIter iteration.  Tiled, a tile's write landed before the next tile's read, so a
  # cell beside a tile boundary saw the updated state on one side and the stage-entry
  # state on the other and the answer depended on fabarray.mfiter_tile_size.  The
  # harness tiles 1024000 8 8, which splits in z -- the direction this stencil reaches.
  # The Closure_BoxParity entry for MYNN25 below does not cover it: that one splits
  # 8 8 1024, so it tiles in x and y only and a k+-1 hazard is invisible to it.
  # KE is added to the 3D plotfile because it is the field that breaks first: it moved
  # by ~2e-3 relative after a single step, which the MYNN length scales then amplified
  # into Kmv/Khv and from there into the solution.
  add_test_tiling_parity(ABL_MYNN25_Tiling   ABL_MRF_Tiling "00010" "00010"
      RUNTIME_OPTIONS "erf.pbl_type=MYNN25 erf.most.pblh_calc=MYNN25 'erf.plot_vars_1=density x_velocity y_velocity z_velocity pressure theta Kmv Khv Lturb KE'"
      VARYING_3D "Lturb Kmv KE" VARYING_2D "pblh u_star")
  # The PBLH smoothing stencil reads a column its own tile does not own, so it
  # needs its own coverage: with the stencil reading off the end of the array the
  # MRF deck differed by 24.5 m in Lturb (12%) between the tiled and untiled runs.
  # MRF and YSU size and fill that halo separately, so both are registered.
  add_test_tiling_parity(ABL_MRF_Tiling_Smooth    ABL_MRF_Tiling "00010" "00010"
      RUNTIME_OPTIONS "erf.enable_pblh_smoothing=true"
      VARYING_3D "Lturb Kmv" VARYING_2D "pblh u_star")
  add_test_tiling_parity(ABL_YSU_Tiling_Smooth    ABL_MRF_Tiling "00010" "00010"
      RUNTIME_OPTIONS "erf.pbl_type=YSU erf.most.pblh_calc=YSU erf.enable_pblh_smoothing=true"
      VARYING_3D "Lturb Kmv" VARYING_2D "pblh u_star")
  # The immersed-boundary-aware MRF and YSU (erf.pbl_ib_aware) build their
  # per-column surface and work arrays on the tile work box; a cube by
  # immersed forcing makes them differ from column to column.
  add_test_tiling_parity(PBL_IBAware_MRF_Tiling    PBL_IBAware_Tiling "00010" "00010"
      VARYING_3D "Kmv" VARYING_2D "pblh u_star")
  add_test_tiling_parity(PBL_IBAware_YSU_Tiling    PBL_IBAware_Tiling "00010" "00010"
      RUNTIME_OPTIONS "erf.pbl_type=YSU erf.most.pblh_calc=YSU"
      VARYING_3D "Kmv" VARYING_2D "pblh u_star")
  # YSU with PBL-height smoothing over a neutral ground (erf-model/ERF#4479).
  # The surface heat flux is round-off whose sign follows the decomposition, and
  # the stability flag took its sign: on this deck Khv beside the cube differed by
  # 9 % between one box and 8 x 8 tiles, and x_velocity by 4e-8 with 16 boxes. Tiles must split x as well as y to change
  # that round-off, so the tiled run uses 8 x 8 x-y tiles (TILED_SIZE). Since #4458 no column of this
  # neutral deck reaches Ribcr, so pblh is the 0.9 z(khi) cap everywhere and only Kmv and Khv must vary.
  add_test_tiling_parity(PBL_IBAware_Neutral_Tiling PBL_IBAware_Neutral "00010" "00010"
      TILED_SIZE "8 8 1024000"
      VARYING_3D "Kmv Khv")
  add_test_box_parity(PBL_IBAware_Neutral_BoxParity PBL_IBAware_Neutral "plt00010"
      COMMON_OPTIONS "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/PBL_IBAware_Neutral_BoxParity/input_sounding"
      REFERENCE_OPTIONS "fabarray.mfiter_tile_size=1024000 1024000 1024000"
      SPLIT_OPTIONS "amr.max_grid_size=8 fabarray.mfiter_tile_size=1024000 1024000 1024000")
endif()
add_test_r(ABL_InflowFile                    ""  "erf_exec" "plt00010")
add_test_r(MoistBubble                       ""  "erf_exec" "plt00010")
# erf.energy_data_log (#4602): the logged total mass and energy of the moist bubble at
# t = 0 against the same sums taken from its plotfile (Tests/check_energy_log.py). The
# bubble starts with cloud water, so the liquid terms are checked; the rain variant checks
# the rain term. No test has ice. Before the fix the log
# used rho*q in place of the mixing ratios and left out rain and ice: 0.4 % off in mass
# and 1.1 % in energy. ERF appends to the log, so the test removes it first.
# 6 significant digits in the log; float sums over the 80 000 cells add about 1e-6
if(ERF_PRECISION STREQUAL "SINGLE")
  set(_energy_tol 1e-4)
else()
  set(_energy_tol 5e-6)
endif()
if(NOT WIN32 AND ERF_TEST_PYTHON)
  set(TEST_NAME MoistBubble_EnergyLog)
  set(TEST_FILES_DIR MoistBubble)
  setup_test()
  unset(TEST_FILES_DIR)
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(${TEST_NAME} sh -c
    "rm -f ${CURRENT_TEST_BINARY_DIR}/energy.log && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/MoistBubble.i max_step=0 erf.plot_int_1=1 erf.check_int=-1 'erf.plot_vars_1=density qv qc temp x_velocity y_velocity z_velocity' erf.energy_data_log=energy.log erf.sum_interval=1 erf.v=1 > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_energy_log.py ${CURRENT_TEST_BINARY_DIR}/plt00000 ${CURRENT_TEST_BINARY_DIR}/energy.log --tol ${_energy_tol}")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  # The same bubble with Kessler rain, 20 steps: rain has formed (up to 3.6e-4 kg/kg, 2.3e-4
  # of the mass), and the last log row (t = 10 s) is compared with plt00020
  set(TEST_NAME MoistBubble_EnergyLogRain)
  set(TEST_FILES_DIR MoistBubble)
  setup_test()
  unset(TEST_FILES_DIR)
  add_test(${TEST_NAME} sh -c
    "rm -f ${CURRENT_TEST_BINARY_DIR}/energy.log && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/MoistBubble.i max_step=20 erf.plot_int_1=20 erf.check_int=-1 erf.moisture_model=Kessler 'erf.plot_vars_1=density qv qc qrain temp x_velocity y_velocity z_velocity' erf.energy_data_log=energy.log erf.sum_interval=1 erf.v=1 > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_energy_log.py ${CURRENT_TEST_BINARY_DIR}/plt00020 ${CURRENT_TEST_BINARY_DIR}/energy.log --row -1 --require-rain --tol ${_energy_tol}")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
endif()
# erf.acoustic_energy_data_log and the TriangularRidge terrain (#5419): a Gaussian acoustic
# pulse over a ridge of slope 0.5 with substepping and beta_s above its stability limit
# (a short, coarse .Exec_dev/AcousticEnergy/inputs_ridge). The logged Ea_pot and Ea_kin at
# t = 0 and after 20 steps must match the sums from plt00000 and plt00020, Ea_tot must not
# grow by more than 1 %, and Ea_pot(0) must be within 5 % of the analytical integral of
# the pulse, p_amp^2/(2 gamma p_0) * (pi R^2/2) * L_y = 5.61e6 J
# (Tests/check_acoustic_energy_log.py). 20 steps are too few to see the instability below
# the beta_s limit (beta_s = 0 also passes), so this guards the diagnostic, the terrain and
# the pulse, not the stability limit. ERF appends to the log, so the test removes it first.
if(NOT WIN32 AND ERF_TEST_PYTHON)
  set(TEST_NAME AcousticEnergy_Ridge)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(${TEST_NAME} sh -c
    "rm -f ${CURRENT_TEST_BINARY_DIR}/acoustic_energy.log && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_acoustic_energy_log.py ${CURRENT_TEST_BINARY_DIR}/acoustic_energy.log ${CURRENT_TEST_BINARY_DIR}/plt00000:1 ${CURRENT_TEST_BINARY_DIR}/plt00020:-1 --tol ${_energy_tol} --expect-pot0 5.61e6")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
endif()
# The moist bubble with Kessler rain (the MoistBubble deck with erf.moisture_model=Kessler
# and the rain fields in the plotfile), restarted from step 4 to step 8 on its constant-dz
# mesh: the restart path set the microphysics' minimum dz only on fitted meshes, so the
# sedimentation substep count of the first restarted step came from an uninitialized
# value and the step never finished. The runner is a cmake -P script (MPI, not Windows).
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(MoistBubble_Kessler_Restart MoistBubble_Kessler_Restart 4 8
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
# The same with erf.lagged_mp_heating: the last step's microphysical heating, which the next
# step's dycore applies, must come back from the checkpoint, or the restart differs.
add_test_restart_parity(MoistBubble_Kessler_LaggedHeating_Restart MoistBubble_Kessler_Restart 4 8
    COMMON_OPTIONS "erf.lagged_mp_heating=true"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
# The same as a pseudo-incompressible run, whose constraint previews the microphysical heating
# (diagnosed in saturated cells, the last step's elsewhere): the restarted run must match.
add_test_restart_parity(MoistBubble_Kessler_PI_Restart MoistBubble_Kessler_Restart 4 8
    COMMON_OPTIONS "erf.compressibility_type=PseudoIncompressible erf.fixed_dt=1.0"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
# The same as a pseudo-incompressible run: its constraint holds rho theta_m = rho theta (1 + R_v/R_d q_v)
# at rho0 theta_m0, so after 10 steps PI DRIFT, max |rho theta_m - rho0 theta_m0| / (rho0 theta_m0),
# is about 1e-6.  (Holding the dry rho theta leaves it at 1e-2 from the start, and taking q_v from
# the state the projection is given, whose moisture a stage updates only after the projection, near 1e-4.)
add_test_pi_drift(MoistBubble_Kessler_PI_Drift MoistBubble_Kessler_Restart -5
    OPTIONS "erf.compressibility_type=PseudoIncompressible erf.fixed_dt=1.0 erf.check_int=-1 erf.plot_int_1=-1")
add_test_restart_parity(CloudChamber_WDM6_Restart CloudChamber_WDM6_Restart 2 4
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
if(ERF_PRECISION STREQUAL "DOUBLE")
add_test_restart_parity(CloudChamber_WDM6_ActiveRestart CloudChamber_WDM6_ActiveRestart 500 1000
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0"
    CHECKER "${CLOUD_CHAMBER_CHECKER}"
    CHECK_MODE "wdm6_active")
endif()
endif()
# Kessler rain over a uniform, laterally periodic layer, with the fine box moved at t = 30 s:
# a regrid must keep the surface rain accumulator.  The center column of the 2D plotfile lies
# in the new fine box.  It accumulates 5.11e-4 mm by t = 60 s (5.11e-4 on the coarse level too);
# rebuilt as zero at the regrid, it reaches only 3.80e-4.  Values with the 0.1364 Kessler
# fall-speed exponent (#5193).
add_test_column_bounds(RegridKeepsPrecipAccum "plt2d00120" 0 "precip_rain_accum"
    "0.00050" "0.00052")
# Boundary-plane output (erf.output_bndry_planes) across a restart: the series in BndryFiles --
# one plane directory per output step and a time.dat of "step time" rows -- must come out of a
# run through a checkpoint as it comes out of a straight run, since erf.input_bndry_planes reads
# it back and stops on a time.dat whose rows do not increase. Each test runs 16^3 ABL to step 8
# three times, planes every 2 steps. The runner is a cmake -P script (MPI, not Windows).
#   _Restart:     restart from step 4, and read the series back. The start-up write used to run
#                 on a restart too, as step 0: it replaced the step-0 plane with the restart
#                 state and appended a "0 t" row. The last row before the restart is left
#                 without its newline, as a time.dat edited or copied by hand may be.
#   _Replay:      the run went on to step 8 after its step-3 checkpoint, the restart replays 4-8,
#                 and step 3 is not an output step. A restart that stops before its first plane
#                 (here: no step at all) must leave time.dat as it was.
#   _Enable:      the output is switched on at the restart, at an output step (4) ...
#   _EnableOff:   ... and between two (3): the series begins at step 4 either way.
#   _StartTime:   output starts 0.05 s into a run whose clock starts at a calendar date
#                 (start_datetime); the checkpoint at step 3 comes before any plane, and the run
#                 went on to step 8 after it: planes at 4, 6, 8 only.
#   _Stale:       both run directories already hold the time.dat of an earlier run; a fresh start
#                 begins a new series instead of appending to it.
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(ABL_BndryPlanes_Restart ABL_BndryPlanes_Restart 4 8
    BNDRY_PLANES_DIR "BndryFiles" BNDRY_PLANES_STEPS "0 2 4 6 8" BNDRY_PLANES_CUT_NEWLINE
    BNDRY_PLANES_READ_INPUT "ABL_BndryPlanes_Read.i"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(ABL_BndryPlanes_Replay ABL_BndryPlanes_Restart 3 8
    CHK_LEG_END 8 BNDRY_PLANES_EARLY_STOP
    BNDRY_PLANES_DIR "BndryFiles" BNDRY_PLANES_STEPS "0 2 4 6 8" FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(ABL_BndryPlanes_Enable ABL_BndryPlanes_Restart 4 8
    CHK_OPTIONS "erf.output_bndry_planes=0"
    BNDRY_PLANES_DIR "BndryFiles" BNDRY_PLANES_FIRST_STEP 4 BNDRY_PLANES_STEPS "4 6 8"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(ABL_BndryPlanes_EnableOff ABL_BndryPlanes_Restart 3 8
    CHK_OPTIONS "erf.output_bndry_planes=0"
    BNDRY_PLANES_DIR "BndryFiles" BNDRY_PLANES_FIRST_STEP 3 BNDRY_PLANES_STEPS "4 6 8"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(ABL_BndryPlanes_StartTime ABL_BndryPlanes_StartTime 3 8
    CHK_LEG_END 8
    BNDRY_PLANES_DIR "BndryFiles" BNDRY_PLANES_STEPS "4 6 8" FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(ABL_BndryPlanes_Stale ABL_BndryPlanes_Restart 4 8
    BNDRY_PLANES_DIR "BndryFiles" BNDRY_PLANES_STALE BNDRY_PLANES_STEPS "0 2 4 6 8"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")

# Boundary planes read field by field (Tests/RunBndryPlanesIngest.cmake): a
# moist writer (u = 10 m/s, qv = 5 g/kg) and a reader that starts dry and at
# rest, whose largest value of the field must come from the planes.
#   _VelocityOnly: velocity read without density. The velocities are checked
#                  against their own boundary types; when they were checked
#                  against the density's, they were never read (u stayed 1e-14).
#   _Qv:           qv read in a build with more than one passive scalar (the fire
#                  coupling's smoke), where the moisture components sit
#                  NSCALARS - 1 above their boundary slots; reading the plane and
#                  the boundary type of the component index left qv at 0.
#                  With one scalar the two coincide and the test checks the plain
#                  read.
#   _RefinedLevel: the reader starts with a refined level on its inflow face. The
#                  gridding that follows level 0 at a fresh start tags level 0,
#                  which fills its ghost cells from the planes; they were read only
#                  after that gridding, and the run stopped with a segmentation
#                  fault in ReadBndryPlanes::interp_in_time.
# Arguments after MAX are further inputs for the reader; with any, the reader's
# last plotfile must hold a refined level.
function(add_test_bndry_planes_ingest TEST_NAME READ_VARS FIELD MIN MAX)
    set(_reader_options "${ARGN}")
    set(_require_level_1 OFF)
    if(_reader_options)
        set(_require_level_1 ON)
    endif()
    # The reader's options go through the -D below as one string, with | between them
    string(REPLACE ";" "|" _reader_options "${_reader_options}")
    set(TEST_FILES_DIR BndryPlanes_Ingest)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DWRITER=${CURRENT_TEST_BINARY_DIR}/BndryPlanes_Ingest_Writer.i"
        "-DREADER=${CURRENT_TEST_BINARY_DIR}/BndryPlanes_Ingest_Reader.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DREAD_VARS=${READ_VARS}"
        "-DFIELD=${FIELD}"
        "-DMIN=${MIN}"
        "-DMAX=${MAX}"
        "-DREADER_OPTIONS=${_reader_options}"
        "-DREQUIRE_LEVEL_1=${_require_level_1}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunBndryPlanesIngest.cmake)
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/writer.log;${CURRENT_TEST_BINARY_DIR}/reader.log;${CURRENT_TEST_BINARY_DIR}/fextrema.log")
endfunction()
add_test_bndry_planes_ingest(BndryPlanes_Ingest_VelocityOnly "velocity" x_velocity 4.5 15.0)
add_test_bndry_planes_ingest(BndryPlanes_Ingest_Qv "temperature density velocity qv" qv 1.0e-4 6.0e-3)
add_test_bndry_planes_ingest(BndryPlanes_Ingest_RefinedLevel "velocity" x_velocity 4.5 15.0
    "amr.max_level=1" "amr.ref_ratio=2 2 2" "amr.n_error_buf=0" "erf.refinement_indicators=box1"
    "erf.box1.max_level=1" "erf.box1.in_box_lo=256. 256. 0." "erf.box1.in_box_hi=512. 768. 512.")
# Planes read on an inflow face that a refined level touches, in an anelastic run
# (Tests/RunBndryPlanesFineLevelInflow.cmake): the writer's planes vary along the face, the
# reader's density is uniform, and divU of the reader's last plotfile must lie within TOL of
# zero on both levels. The coarse/fine fill of the fine level's momenta, which the projection
# makes just before it solves, also set the fine faces on the inflow face (to the value
# interpolated from the coarse level); the projection, for which that face is a Neumann face,
# balanced that value, and the planes' value, put back by the next fill, left a divergence in
# the first fine cells: 6.0e-3 1/s (_XFace) and 4.3e-3 1/s (_YFace) on development, against
# 1.0e-4 and 9.9e-7 now, which is what the solver leaves in these set-ups without a refined
# level on the face (the x faces of _XFace are an inflow and an outflow face, those of _YFace
# are periodic). The reader makes its refined level at the first regrid after a restart.
# The arguments after TOL are options for the reader, except those after WRITER_OPTIONS,
# which go to the writer (_XHiFace turns the writer's flow to -x so that xhi is an inflow face).
# FILES names another directory of decks (default BndryPlanes_AnelasticFineLevelInflow) and
# VARIABLE another plotfile variable to bound (default divU).
function(add_test_bndry_planes_fine_level_inflow TEST_NAME TOL)
    cmake_parse_arguments(_arg "" "FILES;VARIABLE" "WRITER_OPTIONS" ${ARGN})
    # The options go through the -D below as one string each, with | between them
    string(REPLACE ";" "|" _reader_options "${_arg_UNPARSED_ARGUMENTS}")
    string(REPLACE ";" "|" _writer_options "${_arg_WRITER_OPTIONS}")
    set(_files BndryPlanes_AnelasticFineLevelInflow)
    if(_arg_FILES)
        set(_files ${_arg_FILES})
    endif()
    set(TEST_FILES_DIR ${_files})
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DFEXTREMA=${FEXTREMA_EXE}"
        "-DWRITER=${CURRENT_TEST_BINARY_DIR}/${_files}_Writer.i"
        "-DREADER=${CURRENT_TEST_BINARY_DIR}/${_files}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DREADER_OPTIONS=${_reader_options}"
        "-DWRITER_OPTIONS=${_writer_options}"
        "-DTOL=${TOL}"
        "-DVARIABLE=${_arg_VARIABLE}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunBndryPlanesFineLevelInflow.cmake)
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/writer.log;${CURRENT_TEST_BINARY_DIR}/reader.log;${CURRENT_TEST_BINARY_DIR}/fextrema.log")
endfunction()
add_test_bndry_planes_fine_level_inflow(BndryPlanes_AnelasticFineLevelInflow_XFace 1.0e-3
    "geometry.is_periodic=0 1 0" "xlo.type=Inflow" "xhi.type=Outflow"
    "erf.box1.in_box_lo=256. 256. 0." "erf.box1.in_box_hi=512. 768. 512.")
add_test_bndry_planes_fine_level_inflow(BndryPlanes_AnelasticFineLevelInflow_YFace 1.0e-5
    "geometry.is_periodic=1 0 0" "ylo.type=Inflow" "yhi.type=Outflow" "prob.U_0=0.0" "prob.V_0=10.0"
    "erf.box1.in_box_lo=256. 256. 0." "erf.box1.in_box_hi=768. 512. 512.")
add_test_bndry_planes_fine_level_inflow(BndryPlanes_AnelasticFineLevelInflow_XHiFace 1.0e-3
    "geometry.is_periodic=0 1 0" "xlo.type=Outflow" "xhi.type=Inflow" "prob.U_0=-10.0"
    "erf.box1.in_box_lo=512. 256. 0." "erf.box1.in_box_hi=768. 768. 512."
    WRITER_OPTIONS "prob.U_0=-10.0")
# The same faces with the planes of a steady parallel shear flow, u = v = 5 + 0.01 z m/s, and
# a reader that starts from that flow, so that the vertical velocity must stay zero; the
# refined level covers the lower half of the domain from the inflow face. The fine faces on
# the inflow face took the normal velocity interpolated linearly between the plane cell
# centers, whose mean over a plane cell is not the plane value; the coarse level put the plane
# value back on its own face at every step, and the difference in volume flux left through
# the top of the refined level: |w| reached 0.19 m/s after 40 steps on development and grew
# by about 0.05 m/s every 10 steps, on both faces. With the reconstruction from the plane
# value and centered slopes, which keeps the plane's mean over every plane cell, |w| stays
# below 0.026 m/s and decays; that remainder sits in the fine cell at the bottom of the inflow
# face, where the refined level made at the regrid is interpolated from the coarse level.
add_test_bndry_planes_fine_level_inflow(BndryPlanes_AnelasticFineLevelInflowShear_XFace 5.0e-2
    FILES BndryPlanes_AnelasticFineLevelInflowShear VARIABLE z_velocity
    "geometry.is_periodic=0 1 0" "xlo.type=Inflow" "xhi.type=Outflow"
    "erf.box1.in_box_lo=256. 256. 0." "erf.box1.in_box_hi=512. 768. 512.")
add_test_bndry_planes_fine_level_inflow(BndryPlanes_AnelasticFineLevelInflowShear_YFace 5.0e-2
    FILES BndryPlanes_AnelasticFineLevelInflowShear VARIABLE z_velocity
    "geometry.is_periodic=1 0 0" "ylo.type=Inflow" "yhi.type=Outflow"
    "erf.box1.in_box_lo=256. 256. 0." "erf.box1.in_box_hi=768. 512. 512.")
# Planes ingested on the x faces of a y-periodic domain, from a writer whose planes vary
# along y (Tests/RunBndryPlanesGold.cmake): the ghost cells beside the x faces at the y seam
# take the plane at the periodic image, as the interior cells across the seam do. The reader's
# plotfile is compared with its gold; the near-side fill of development changed y_velocity by
# 2.7 % of its norm there after 10 steps. The gold also records the velocity components that are
# nodal along a face read between the two plane cells either side of the node (1.7 % in
# y_velocity). The gold records the new fill, not a physical answer (the reader's window is not a
# period of the writer's field); the BndryPlaneIndex gtests carry the check of the index
# arithmetic.
function(add_test_bndry_planes_gold TEST_NAME WRITER_INPUT PLTFILE)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DWRITER=${CURRENT_TEST_BINARY_DIR}/${WRITER_INPUT}"
        "-DREADER=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPLTFILE=${PLTFILE}"
        "-DGOLD=${PLOT_GOLD}"
        "-DRTOL=${ERF_TEST_FCOMPARE_RTOL}"
        "-DATOL=${ERF_TEST_FCOMPARE_ATOL}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunBndryPlanesGold.cmake)
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/writer.log;${CURRENT_TEST_BINARY_DIR}/reader.log;${CURRENT_TEST_BINARY_DIR}/fcompare.log")
endfunction()
add_test_bndry_planes_gold(BndryPlanes_PeriodicSeam "BndryPlanes_PeriodicSeam_Writer.i" "plt00010")
endif()
add_test_r(SquallLine_2D                     ""  "erf_exec" "plt00010")
add_test_r(SuperCell_3D                      ""  "erf_exec" "plt00010")
if(ERF_ENABLE_NETCDF)
  # Distributed terrain ownership and gridded forest interpolation are both
  # exercised by this one-step, two-rank regression.  The NetCDF files are
  # static fixtures so CI does not require ncgen.
  add_test_r(BellForest                       ""  "erf_exec" "plt00001"
      FCOMPARE_RTOL "2.0e-9" FCOMPARE_ATOL "2.0e-9")
  set_property(TEST BellForest APPEND PROPERTY LABELS "netcdf")
endif()
if(ERF_ENABLE_PARTICLES)
  # Production regression: protect the fixed SuperDroplets water-field
  # contract against confusing the constructor sentinel with state width.
  add_test_plotfile_header(Plotfile3D_SuperDropletsSelection "" "erf_exec" "plt00000")
  add_test_r(ParticleAdvect                  ""  "erf_exec" "plt00010" RUNTIME_OPTIONS "erf.vert_implicit=false ")
  add_test_r(ParticleWoA                     ""  "erf_exec" "plt00010" RUNTIME_OPTIONS "erf.vert_implicit=false ")
  add_test_r(ParticleAdvect_AMR1_box         ""  "erf_exec" "plt00050" RUNTIME_OPTIONS "erf.vert_implicit=false ")
  add_test_sdm(ParticleAdvect_AMR1_pcount      ""  "erf_exec" "plt00050" 2e-8 3e-9 RUNTIME_OPTIONS "erf.vert_implicit=false ")
  # Skip AMR2_pcount for Debug/RelWithDebInfo builds with AMD GPUs (it freezes!)
  if((CMAKE_BUILD_TYPE STREQUAL "Release") OR (NOT ERF_ENABLE_HIP))
    add_test_sdm(ParticleAdvect_AMR2_pcount    ""  "erf_exec" "plt00050" 1e-7 5e-9 RUNTIME_OPTIONS "erf.vert_implicit=false ")
  endif()
endif( )
# The option name used to be misspelled (ERF_ENABLE_RRGMTP), which kept this
# test unregistered; Tests/test_files/Radiation has never existed, so it is
# registered only once someone adds the inputs.
if(ERF_ENABLE_RRTMGP AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_files/Radiation")
  add_test_r(Radiation                       ""  "erf_exec" "plt00010" RUNTIME_OPTIONS "erf.vert_implicit=false ")
  set_property(TEST Radiation APPEND PROPERTY LABELS "radiation")
endif()

# Exercise the complete RRTMGP -> raw forcing -> terrain correction -> SLM
# path. Flat terrain has an exact factor of one, so no gold file is needed.
if(ERF_ENABLE_RRTMGP AND ERF_ENABLE_FCOMPARE AND NOT WIN32)
  set(TEST_NAME TopographicRadiation_FlatParity)
  set(TEST_FILES_DIR TopographicRadiationFlat)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
      "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
      "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
      "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
      "-DNRANKS=${NP}"
      "-DTEST_EXE=${TEST_EXE}"
      "-DCONFIG=$<CONFIG>"
      "-DINPUT=${CURRENT_TEST_BINARY_DIR}/TopographicRadiationFlat.i"
      "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
      "-DFCOMPARE=${FCOMPARE_EXE}"
      "-DFEXTREMA=${FEXTREMA_EXE}"
      "-DRRTMGP_ROOT=${PROJECT_SOURCE_DIR}/Submodules/RRTMGP"
      -P ${PROJECT_SOURCE_DIR}/Tests/RunTopographicRadiationFlat.cmake)
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 900
      PROCESSORS ${NP}
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression;radiation;option-parity"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/topo_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/topo_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/plt00003_parity.log;${CURRENT_TEST_BINARY_DIR}/plt_lsm_2D_00003_parity.log")
  # setup_test() reads TEST_FILES_DIR whenever it is set, so leaving it here made every
  # later setup_test() caller copy this folder (ThinBody_GradP then had no inputs file)
  unset(TEST_NAME)
  unset(TEST_FILES_DIR)
endif()

# A fixed-sun height-map building on flat ground must shadow the direct beam
# delivered by RRTMGP to SLM. The cube and its shadow cross x/y box boundaries.
if(ERF_ENABLE_RRTMGP AND ERF_ENABLE_FCOMPARE AND NOT WIN32)
  set(TEST_NAME ImmersedBuildingRadiation_SLM)
  set(TEST_FILES_DIR ImmersedBuildingRadiationSLM)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
      "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
      "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
      "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
      "-DNRANKS=${NP}"
      "-DTEST_EXE=${TEST_EXE}"
      "-DCONFIG=$<CONFIG>"
      "-DINPUT=${CURRENT_TEST_BINARY_DIR}/ImmersedBuildingRadiationSLM.i"
      "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
      "-DFEXTREMA=${FEXTREMA_EXE}"
      "-DRRTMGP_ROOT=${PROJECT_SOURCE_DIR}/Submodules/RRTMGP"
      "-DHEIGHT_FILE=${PROJECT_SOURCE_DIR}/Tests/test_files/IBSEB_Cube/cube_40m_10m_32x32.txt"
      -P ${PROJECT_SOURCE_DIR}/Tests/RunImmersedBuildingRadiationSLM.cmake)
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600
      PROCESSORS ${NP}
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression;radiation;immersed-forcing;slm"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/run/simulation.log")
  unset(TEST_NAME)
  unset(TEST_FILES_DIR)
endif()

# The same immersed-building fixture through TwoStream: retain its direct beam,
# apply the shared correction, and pass direct/diffuse forcing to SLM.  The
# runner's RRTMGP data setup is optional because this path has no table files.
if(ERF_ENABLE_MPI AND ERF_ENABLE_FCOMPARE AND NOT WIN32)
  set(TEST_NAME ImmersedBuildingRadiation_TwoStream_SLM)
  set(TEST_FILES_DIR ImmersedBuildingRadiationSLM)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
      "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
      "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
      "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
      "-DNRANKS=${NP}"
      "-DTEST_EXE=${TEST_EXE}"
      "-DCONFIG=$<CONFIG>"
      "-DINPUT=${CURRENT_TEST_BINARY_DIR}/ImmersedBuildingRadiationSLM.i"
      "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
      "-DFEXTREMA=${FEXTREMA_EXE}"
      "-DHEIGHT_FILE=${PROJECT_SOURCE_DIR}/Tests/test_files/IBSEB_Cube/cube_40m_10m_32x32.txt"
      "-DRUNTIME_OPTIONS=erf.radiation_model=TwoStream erf.fixed_total_solar_irradiance=1361"
      "-DALLOW_ZERO_SHADOW_SW=ON"
      -P ${PROJECT_SOURCE_DIR}/Tests/RunImmersedBuildingRadiationSLM.cmake)
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600
      PROCESSORS ${NP}
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression;radiation;immersed-forcing;slm;twostream"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/run/simulation.log")
  unset(TEST_NAME)
  unset(TEST_FILES_DIR)
endif()

# RRTMGP (its AMReX backend, which needs netCDF and not the RRTMGP library) driving the
# force-restore ground, RRTMGP every third step: the down fluxes the ground holds between
# RRTMGP calls, its net radiation from them at every step, RRTMGP's lower boundary, and a
# restart between two calls (Tests/check_rrtmgp_seb_held_down.py). The tables come from
# the RRTMGP submodule, so the test is skipped when it is not checked out.
set(_rrtmgp_seb_tables
    "${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/rrtmgp/data/rrtmgp-data-sw-g224-2018-12-04.nc"
    "${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/rrtmgp/data/rrtmgp-data-lw-g256-2018-12-04.nc"
    "${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/extensions/cloud_optics/rrtmgp-cloud-optics-coeffs-sw.nc"
    "${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/extensions/cloud_optics/rrtmgp-cloud-optics-coeffs-lw.nc")
set(_rrtmgp_seb_tables_found TRUE)
foreach(_table IN LISTS _rrtmgp_seb_tables)
  if(NOT EXISTS "${_table}")
    set(_rrtmgp_seb_tables_found FALSE)
  endif()
endforeach()
if(ERF_ENABLE_NETCDF AND ERF_ENABLE_FCOMPARE AND ERF_TEST_PYTHON AND NOT WIN32 AND _rrtmgp_seb_tables_found)
  set(TEST_NAME RRTMGP_SEBHeldDown)
  set(TEST_FILES_DIR RRTMGP_SEBHeldDown)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
      "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
      "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
      "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
      "-DNRANKS=${NP}"
      "-DTEST_EXE=${TEST_EXE}"
      "-DCONFIG=$<CONFIG>"
      "-DINPUT=${CURRENT_TEST_BINARY_DIR}/RRTMGP_SEBHeldDown.i"
      "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
      "-DFCOMPARE=${FCOMPARE_EXE}"
      "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
      "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_rrtmgp_seb_held_down.py"
      "-DRRTMGP_ROOT=${PROJECT_SOURCE_DIR}/Submodules/RRTMGP"
      -P ${PROJECT_SOURCE_DIR}/Tests/RunRRTMGPSEBHeldDown.cmake)
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 900
      PROCESSORS ${NP}
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression;radiation"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/coupled/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/restart.log;${CURRENT_TEST_BINARY_DIR}/wall/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow/simulation.log;${CURRENT_TEST_BINARY_DIR}/snow_restart/restart.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
  unset(TEST_NAME)
  unset(TEST_FILES_DIR)
endif()

# erf.rad_cloud_fraction is checked when RRTMGP is set up, before its tables are read, so
# these need neither the tables nor the RRTMGP library: shoc without SHOC, an unknown name,
# and shoc without subcolumn sampling (the deck sets erf.rad_do_subcol_sampling = false),
# under which SHOC's fractional cloud would overstate the cloud optical depth
if(ERF_ENABLE_NETCDF)
  set(_rad_cf_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/RRTMGP_SEBHeldDown)
  add_test_abort(RRTMGP_CloudFraction_NeedsShoc ${_rad_cf_dir} RRTMGP_SEBHeldDown.i
                 "erf.rad_cloud_fraction = shoc needs SHOC as the PBL scheme"
                 "erf.rad_cloud_fraction=shoc")
  add_test_abort(RRTMGP_CloudFraction_Unknown ${_rad_cf_dir} RRTMGP_SEBHeldDown.i
                 "erf.rad_cloud_fraction must be binary or shoc"
                 "erf.rad_cloud_fraction=fractional")
  add_test_abort(RRTMGP_CloudFraction_NeedsSampling ${_rad_cf_dir} RRTMGP_SEBHeldDown.i
                 "erf.rad_cloud_fraction = shoc needs erf.rad_do_subcol_sampling = true"
                 "erf.pbl_type=NATIVE_SHOC erf.les_type=None erf.rad_cloud_fraction=shoc")
  set_property(TEST RRTMGP_CloudFraction_NeedsShoc RRTMGP_CloudFraction_Unknown RRTMGP_CloudFraction_NeedsSampling APPEND PROPERTY LABELS "radiation;netcdf")
  unset(_rad_cf_dir)
endif()

# TwoStream radiation needs no external library and no gold plotfiles: the
# column-physics checker verifies the vertical structure of the heating
# rates, and the header test verifies that qsrc_sw/qsrc_lw are written.
# The column test runs through cmake -P and execute_process, which needs a
# launcher and a resolved executable path; the Windows job builds without
# MPI and resolves test executables through sh -c globs, so it is skipped
# there like the other script-driven tests.
if(ERF_ENABLE_MPI AND NOT WIN32)
  add_test_two_stream_radiation(TwoStream_ColumnHeating "plt00002")
  # End-to-end TwoStream/SLM coupling: the sweep publishes its beam and broadband
  # surface fluxes, SLM consumes the derived VIS/NIR direct/diffuse fields, and its
  # four albedos feed the next gray sweep through the shared spectral combination.
  set(TEST_FILES_DIR "TwoStream_SLM")
  add_test_two_stream_radiation(TwoStream_SLM "plt00002"
      SLM_SHORTWAVE_COMPONENTS "plt_lsm_00002"
      SLM_SHORTWAVE_TOTAL "plt_lsm_2D_00002")
  unset(TEST_FILES_DIR)
  # Same column over a Witch-of-Agnesi hill on a terrain-fitted mesh: the
  # layer thicknesses come from the nodal heights, every column differs, and
  # the runner's 1-rank vs NRANKS comparison of the diagnostics CSV has a
  # real signal (rank-local means fail it).
  add_test_two_stream_radiation(TwoStream_ColumnHeating_Terrain "plt00002")
  # Two levels. The same column physics must hold on the fine level, which runs
  # its own sweep: CHECK_LEVELS 0 1 runs the vertical-structure assertions on
  # both, so a fine level left at the allocation's zero heating fails the
  # "qsrc_sw is zero everywhere" check. The refinement patch is tagged (not an
  # explicit erf.boxN), so amr.refine_whole_domain_dir = 2 is what makes it span
  # z -- which is also the remediation the model's abort recommends.
  add_test_two_stream_radiation(TwoStream_ColumnHeating_TwoLevel "plt00002"
                                CHECK_LEVELS 0 1)
endif()

# One step of a deck, which passes if the run ends normally. It compares nothing with a gold,
# so it also runs in single precision; label "eb_build".
function(add_test_eb_build TEST_NAME SOURCE_DIR INPUT_FILE)
    set(CURRENT_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${CURRENT_TEST_BINARY_DIR})
    file(GLOB TEST_FILES "${SOURCE_DIR}/*")
    file(COPY ${TEST_FILES} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")

    if(ERF_ENABLE_MPI)
        set(MPI_COMMANDS "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}")
    else()
        unset(MPI_COMMANDS)
    endif()

    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_FILE} max_step=1 erf.plot_int_1=-1 erf.plot_int_2=-1 erf.check_int=-1 amrex.call_addr2line=0 > ${test_log} 2>&1")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "eb_build"
        ATTACHED_FILES_ON_FAIL "${test_log}"
    )
endfunction(add_test_eb_build)

if(NOT WIN32)
  add_test_abort(EB_SurfaceLayerRequiresDiffusion ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "needs a diffusive closure" "erf.les_type=None")
  # EB roughness input failures must be diagnosed on the host before filling the field.
  add_test_abort(EB_RoughnessFileMalformed ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "expected exactly three numbers" "erf.most.roughness_file_name=roughness_malformed.txt")
  add_test_abort(EB_RoughnessFileInvalidNumber ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "invalid number for z0" "erf.most.roughness_file_name=roughness_invalid_number.txt")
  add_test_abort(EB_RoughnessFileOverflow ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "number out of range for z0" "erf.most.roughness_file_name=roughness_overflow.txt")
  add_test_abort(EB_RoughnessFileUnderflow ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "number out of range for z0" "erf.most.roughness_file_name=roughness_underflow.txt")
  add_test_abort(EB_RoughnessFileNonfiniteCoordinate ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "x must be finite" "erf.most.roughness_file_name=roughness_nonfinite_coordinate.txt")
  add_test_abort(EB_RoughnessFileNonpositive ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "z0 must be finite and strictly positive" "erf.most.roughness_file_name=roughness_nonpositive.txt")
  add_test_abort(EB_RoughnessFileNonfiniteZ0 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "z0 must be finite and strictly positive" "erf.most.roughness_file_name=roughness_nonfinite_z0.txt")
  add_test_abort(EB_RoughnessFileDuplicate ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "duplicate grid location" "erf.most.roughness_file_name=roughness_duplicate.txt")
  add_test_abort(EB_RoughnessFileMissingCoverage ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "missing horizontal model coordinate" "erf.most.roughness_file_name=roughness_missing.txt")
  add_test_abort(EB_RoughnessFileEmpty ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "holds no .x, y, z0. triples" "erf.most.roughness_file_name=roughness_empty.txt")
  add_test_abort(EB_RoughnessFileNotFound ${CMAKE_CURRENT_SOURCE_DIR}/test_files/EB_SurfaceLayerActivation
                 EB_SurfaceLayerActivation.i "Could not open the MOST roughness file" "erf.most.roughness_file_name=roughness_does_not_exist.txt")
  # Inputs that used to index past an array or divide by zero (#4620, #4624)
  add_test_abort(AnelasticWallDiffusion_AxisOutOfRange ${CMAKE_CURRENT_SOURCE_DIR}/test_files/AnelasticWallDiffusion_X
                 AnelasticWallDiffusion_X.i "prob.axis must be 0, 1 or 2" "prob.axis=3")
  add_test_abort(ScalarAdvDiff_ZeroRadius ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU
                 ScalarAdvectionUniformU.i "prob.rad_0 must be > 0 for prob.prob_type = 11, 12 and 13" "prob.rad_0=0")
  # 6th-order numerical diffusion is deactivated: a nonzero erf.num_diff_coeff stops (#5246)
  add_test_abort(IVA_NumDiff_Deactivated ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IVA_NumDiff
                 IVA_NumDiff.i "erf.num_diff_coeff must be 0" "")
endif()

# Static refinement boxes given by box-only refinement indicators (#5184), on RefineBoxes.i: two
#   boxes at level 1 (box1, box2) and one at level 2 (box3, inside box2).
#   - NetCDFTwoBoxesPerLevel: every box keeps its place in boxes_at_level (a later indicator at the
#     same level used to drop the earlier one's box) and the NetCDF files are numbered across the
#     levels, _d01 (level 0), _d02 and _d03 (level 1), _d04 (level 2), rather than the second box of
#     level 1 and the box of level 2 both writing _d03.  With ncdump, each file's size is checked
#     against its region.
#   - NetCDFLevelWithoutBox: box3 alone registers no box at level 1, and level 2 still writes _d03.
#   - NetCDFLoweredBoxInsideAnother: with amr.max_level = 1, box3 (max_level = 2) is refined to
#     level 1, inside box2, and writes no file of its own.
#   - RealSpaceAboveMaxLevel: box3 alone with amr.max_level = 1 is refined to level 1 (it used to stop
#     the run as an unrecognized indicator).
#   - IndexSpaceAboveMaxLevel: the same in index space stops the run, since its indices belong to a
#     level the run does not have.
#   - InvertedBox, BoxAboveDomain, InvertedIndexBox: a box that is not a box, or lies outside the
#     domain, stops the run (it used to be stored as an invalid box and the run went on).
#   - MovingBox: box1 moving in x has, after the run, the level-1 grids that box1 placed where it has
#     moved to has from the start.
if(NOT WIN32)
  function(add_test_refine_boxes TEST_NAME RUNTIME_OPTIONS CHECK_COMMAND)
    set(TEST_FILES_DIR RefineBoxes)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    # @RUN@ in the check stands for the launcher and executable, for a second run
    string(REPLACE "@RUN@" "${MPI_FCOMP_COMMANDS} ${TEST_EXE}" CHECK_COMMAND "${CHECK_COMMAND}")
    add_test(NAME ${TEST_NAME} COMMAND sh -c
        "rm -f plt00000_d*.nc && ( ${MPI_FCOMP_COMMANDS} ${TEST_EXE} RefineBoxes.i amrex.call_addr2line=0 ${RUNTIME_OPTIONS} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${CHECK_COMMAND}")
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;refinement" ATTACHED_FILES_ON_FAIL "${_log}")
  endfunction(add_test_refine_boxes)

  if(ERF_ENABLE_NETCDF)
    find_program(ERF_NCDUMP_EXE ncdump HINTS "${NETCDF_LIBDIR}/../bin" "${NETCDF_PREFIX}/bin")
    set(_nc_files "ls plt00000_d*.nc && test -f plt00000_d01.nc && test -f plt00000_d02.nc && test -f plt00000_d03.nc && test -f plt00000_d04.nc && ! test -e plt00000_d05.nc")
    if(ERF_NCDUMP_EXE)
      # The size of each file: level 0 is 32 x 32 x 8; box1 is 16 x 16 and box2 32 x 32 cells of
      #   level 1, box3 32 x 32 cells of level 2
      set(_nc_sizes "")
      foreach(_f_n 01:32 02:16 03:32 04:32)
        string(REPLACE ":" ";" _f_n "${_f_n}")
        list(GET _f_n 0 _f)
        list(GET _f_n 1 _n)
        string(APPEND _nc_sizes " && ${ERF_NCDUMP_EXE} -h plt00000_d${_f}.nc | grep -q 'nx = ${_n} ;' && ${ERF_NCDUMP_EXE} -h plt00000_d${_f}.nc | grep -q 'ny = ${_n} ;' && ${ERF_NCDUMP_EXE} -h plt00000_d${_f}.nc | grep -q 'nz = 8 ;'")
      endforeach()
      string(APPEND _nc_files "${_nc_sizes}")
    endif()
    add_test_refine_boxes(RefineBoxes_NetCDFTwoBoxesPerLevel "erf.plotfile_type_1=netcdf" "${_nc_files}")
    add_test_refine_boxes(RefineBoxes_NetCDFLevelWithoutBox "erf.plotfile_type_1=netcdf erf.refinement_indicators=box3"
        "ls plt00000_d*.nc && test -f plt00000_d01.nc && ! test -e plt00000_d02.nc && test -f plt00000_d03.nc && ! test -e plt00000_d04.nc")
    add_test_refine_boxes(RefineBoxes_NetCDFLoweredBoxInsideAnother "erf.plotfile_type_1=netcdf amr.max_level=1"
        "ls plt00000_d*.nc && test -f plt00000_d01.nc && test -f plt00000_d02.nc && test -f plt00000_d03.nc && ! test -e plt00000_d04.nc")
    set_property(TEST RefineBoxes_NetCDFTwoBoxesPerLevel RefineBoxes_NetCDFLevelWithoutBox RefineBoxes_NetCDFLoweredBoxInsideAnother APPEND PROPERTY LABELS "netcdf")
  endif()
  add_test_refine_boxes(RefineBoxes_RealSpaceAboveMaxLevel "amr.max_level=1 erf.refinement_indicators=box3"
      "test -d plt00000/Level_1 && ! test -e plt00000/Level_2")
  add_test_abort(RefineBoxes_IndexSpaceAboveMaxLevel ${CMAKE_CURRENT_SOURCE_DIR}/test_files/RefineBoxes RefineBoxes.i
      "gives its box in index space at max_level = 2, above amr.max_level = 1"
      "amr.max_level=1 erf.refinement_indicators=bad erf.bad.max_level=2 erf.bad.in_box_lo_indices=16 16 erf.bad.in_box_hi_indices=31 31")
  add_test_abort(RefineBoxes_InvertedBox ${CMAKE_CURRENT_SOURCE_DIR}/test_files/RefineBoxes RefineBoxes.i
      "erf.box1: in_box_hi must exceed in_box_lo in every direction"
      "erf.box1.in_box_lo=0.375 0.375 erf.box1.in_box_hi=0.125 0.125")
  add_test_abort(RefineBoxes_BoxAboveDomain ${CMAKE_CURRENT_SOURCE_DIR}/test_files/RefineBoxes RefineBoxes.i
      "erf.box1: in_box_hi must exceed in_box_lo in every direction, and the box must overlap the domain"
      "erf.box1.in_box_lo=0.125 0.125 0.5 erf.box1.in_box_hi=0.375 0.375 0.75")
  add_test_abort(RefineBoxes_InvertedIndexBox ${CMAKE_CURRENT_SOURCE_DIR}/test_files/RefineBoxes RefineBoxes.i
      "erf.bad: in_box_hi_indices must be at least in_box_lo_indices"
      "amr.max_level=1 erf.refinement_indicators=bad erf.bad.max_level=1 erf.bad.in_box_lo_indices=31 31 erf.bad.in_box_hi_indices=16 16")
  # box1 moves 0.125 (4 level-0 cells) in x over the first 1e-4 s and then stops; level 1 is remade
  #   every step, and its grids at step 2 must be those of box1 placed there from the start
  add_test_refine_boxes(RefineBoxes_MovingBox
      "amr.max_level=1 erf.refinement_indicators=box1 erf.regrid_int=1 max_step=2 erf.plot_int_1=2 erf.plot_file_1=moving erf.box1.move_start_time=0 erf.box1.move_stop_time=1.e-4 erf.box1.move_speed_x=1250 erf.box1.move_speed_y=0"
      "@RUN@ RefineBoxes.i amrex.call_addr2line=0 amr.max_level=1 erf.refinement_indicators=box1 erf.regrid_int=1 max_step=2 erf.plot_int_1=2 erf.plot_file_1=static erf.box1.in_box_lo=0.25 0.125 erf.box1.in_box_hi=0.5 0.375 > static.log 2>&1 && grep '^((' moving00002/Level_1/Cell_H > moving.boxes && grep '^((' static00002/Level_1/Cell_H > static.boxes && cat moving.boxes && cmp moving.boxes static.boxes && grep -q '((16,8,0) (31,23,7) (0,0,0))' moving.boxes")
endif()

# A moist run's temperature planes need the qv planes to be converted back to theta: reading
# them without qv (the planes BndryPlanes_MoistTemperature writes), and writing them without qv
# from a moist run, both stop (erf-model/ERF#4290)
set(_bp_moist_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/BndryPlanes_MoistTemperature)
# The read test needs the planes BndryPlanes_MoistTemperature writes, a field-bounds test that is
# defined only with MPI and not on Windows; without it CTest would run the read test anyway
if(ERF_ENABLE_MPI AND NOT WIN32)
  add_test_abort(BndryPlanes_MoistTemperature_ReadWithoutQv ${_bp_moist_dir}
                 BndryPlanes_MoistTemperature.i
                 "reads temperature but not qv"
                 "erf.bndry_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/BndryPlanes_MoistTemperature/BndryFiles 'erf.bndry_input_var_names=temperature density velocity'")
  set_tests_properties(BndryPlanes_MoistTemperature_ReadWithoutQv PROPERTIES FIXTURES_REQUIRED BndryPlanesMoist)

  # A reader that ends at the last plane time to within round-off: the writer's 60 steps of 0.02 s
  # sum to 1.2000000000000006, and the reader's 75 steps of 0.016 s to 1.2000000000000008, 2 ULP
  # past the last plane.  The reader stopped there on the bounds check of read_input_files.
  set(_bp_end_bin ${CMAKE_CURRENT_BINARY_DIR}/test_files/BndryPlanes_MoistTemperature_ReadToLastPlane)
  file(MAKE_DIRECTORY ${_bp_end_bin})
  file(COPY ${_bp_moist_dir}/BndryPlanes_MoistTemperature.i ${_bp_moist_dir}/input_sounding
       DESTINATION ${_bp_end_bin})
  resolve_test_exe("" "erf_exec" _bp_end_exe)
  add_test(NAME BndryPlanes_MoistTemperature_ReadToLastPlane
           COMMAND sh -c "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${_bp_end_exe} BndryPlanes_MoistTemperature.i erf.bndry_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/BndryPlanes_MoistTemperature/BndryFiles max_step=75 erf.fixed_dt=0.016 erf.plot_int_1=-1 erf.check_int=-1 amrex.call_addr2line=0 > ReadToLastPlane.log 2>&1 || ( tail -n 20 ReadToLastPlane.log && false )"
           WORKING_DIRECTORY ${_bp_end_bin})
  set_tests_properties(BndryPlanes_MoistTemperature_ReadToLastPlane PROPERTIES
                       TIMEOUT 600 PROCESSORS 1 LABELS "regression"
                       FIXTURES_REQUIRED BndryPlanesMoist
                       ATTACHED_FILES_ON_FAIL "${_bp_end_bin}/ReadToLastPlane.log")
endif()
if(ERF_ENABLE_WINDFARM)
  # erf-model/ERF#5071: a wind-farm model without erf.windfarm_loc_type reads no turbine table, so it
  # must stop at start-up and name the input
  add_test_abort(WindFarm_Fitch_NoLocType ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU
                 ScalarAdvectionUniformU.i
                 "erf.windfarm_type = Fitch needs erf.windfarm_loc_type"
                 "erf.windfarm_type=Fitch")
endif()
add_test_abort(BndryPlanes_MoistTemperature_WriteWithoutQv ${_bp_moist_dir}
               BndryPlanes_MoistTemperature_Write.i
               "writes temperature but not qv"
               "'erf.bndry_output_var_names=temperature density velocity'")

# Reading and writing boundary planes in one folder would replace the planes being read; the
# folder names differ only in spelling (_SameFolder) or reach it through a symbolic link
# (_SameFolderLink, link made here at configure time). Not on Windows, whose path spelling and
# links this does not cover.
if(NOT WIN32)
  add_test_abort(ABL_BndryPlanes_SameFolder
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ABL_BndryPlanes_Restart
                 ABL_BndryPlanes_Restart.i
                 "name the same folder"
                 "erf.input_bndry_planes=1 erf.bndry_file=./BndryFiles/ erf.bndry_input_var_names=velocity")
  add_test_abort(ABL_BndryPlanes_SameFolderLink
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ABL_BndryPlanes_Restart
                 ABL_BndryPlanes_Restart.i
                 "name the same folder"
                 "erf.input_bndry_planes=1 erf.bndry_file=BndryIn erf.bndry_input_var_names=velocity")
  set(_bp_link_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/ABL_BndryPlanes_SameFolderLink")
  file(MAKE_DIRECTORY "${_bp_link_dir}/BndryFiles")
  if(NOT EXISTS "${_bp_link_dir}/BndryIn")
    file(CREATE_LINK "BndryFiles" "${_bp_link_dir}/BndryIn" SYMBOLIC)
  endif()

endif()

# Input checks of the k-eqn RANS canopy terms (ERF_CanopyTurbulence.H). add_test_abort
# runs through sh and tee, so these stay off Windows like the other abort tests.
if(NOT WIN32)
  set(_canopy_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ForestCanopyRANS_Uniform)
  add_test_abort(ForestCanopyRANS_NeedsKEqn ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "needs erf.rans_type = kEqn on every"
                 "erf.rans_type=None erf.les_type=Smagorinsky erf.Cs=0.1")
  add_test_abort(ForestCanopyRANS_NeedsForest
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBLH_FinePatch PBLH_FinePatch.i
                 "erf.forest_canopy_tke = true needs a forest"
                 "erf.forest_canopy_tke=1")
  add_test_abort(ForestCanopyRANS_BetaPRange ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.forest_canopy_beta_p must be in"
                 "erf.forest_canopy_beta_p=1.5")
  add_test_abort(ForestCanopyRANS_BetaDRange ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.forest_canopy_beta_d must be finite and not negative"
                 "erf.forest_canopy_beta_d=-1")
  add_test_abort(ForestCanopyRANS_AlphaRange ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.forest_canopy_length_alpha must be in"
                 "erf.forest_canopy_length_alpha=1.5")
  # The length cap with the explicit TKE dissipation is stiff: the run stops
  add_test_abort(ForestCanopyRANS_NeedsImplicitDissipation ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "needs erf.implicit_tke_dissipation = true on every level"
                 "erf.implicit_tke_dissipation=0")
  # Input checks of the realizability cap (erf.rans_realizability)
  # a per-level list with different entries switches the cap on at a level without the
  # k-eqn closure: abort
  add_test_abort(RANSRealizability_NeedsKEqn ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.rans_realizability needs erf.rans_type = kEqn"
                 "erf.rans_type=None erf.les_type=Smagorinsky erf.Cs=0.1 erf.forest_canopy_tke=false 'erf.rans_realizability=0.309 0.5'")
  # Rt_min between the pole of cmu (-3.59869) and the old bound -3.6 was accepted, and a
  # strongly unstable cell then got a negative cmu (erf-model/ERF#4516): abort. The bound
  # prints as -3.5986889 in double and -3.5986888 in single precision.
  add_test_abort(RANS_RtMinBelowCmuPole ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.Rt_min must be > -3.598688. for the k-eqn RANS"
                 "erf.Rt_min=-3.599")
  # With Cmu0 = 0.3 the numerator of cmu is zero at -2.78, above the default Rt_min = -3, so
  # cmu < 0 in unstable air although Rt_min is above the pole: abort
  add_test_abort(RANS_RtMinBelowCmuNumeratorZero ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.Rt_min must be > -erf.Cmu0/0.108"
                 "erf.Cmu0=0.3")
  # Input checks of the long-tail stable mixing (erf.rans_long_tail_length)
  add_test_abort(RANSLongTail_Range ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.rans_long_tail_length must be finite and >= 0"
                 "erf.rans_long_tail_length=-1")
  add_test_abort(RANSLongTail_NeedsKEqn ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.rans_long_tail_length needs erf.rans_type = kEqn"
                 "erf.rans_type=None erf.les_type=Smagorinsky erf.Cs=0.1 erf.forest_canopy_tke=false 'erf.rans_long_tail_length=30 50'")
  add_test_abort(RANSLongTail_NeedsNoPBL ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "erf.rans_long_tail_length needs erf.pbl_type = None"
                 "erf.use_fft=false erf.pbl_type=YSU erf.rans_long_tail_length=30")
  add_test_abort(RANSLongTail_NeedsConsistentDiffusivities ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "erf.rans_long_tail_length needs erf.rans_consistent_diffusivities = true"
                 "erf.use_fft=false erf.rans_consistent_diffusivities=false erf.rans_long_tail_length=30")
  add_test_abort(RANSRealizability_Range ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.rans_realizability must be 0 .off. or in"
                 "erf.rans_realizability=20")
  # on a deck with a surface layer, which the PBL scheme needs before the cap check runs
  add_test_abort(RANSRealizability_NeedsNoPBL ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "erf.rans_realizability needs erf.pbl_type = None"
                 "erf.use_fft=false erf.pbl_type=YSU erf.rans_realizability=0.309")
  # Input checks of the log-consistent shear of the closure (erf.rans_shear_stencil)
  add_test_abort(RANSShearStencil_UnknownName ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "Unknown enum: loglaw in AMREX_ENUM.RANSShearStencil"
                 "erf.use_fft=false erf.rans_shear_stencil=loglaw")
  # a per-level list names a level without the k-eqn closure: abort
  add_test_abort(RANSShearStencil_NeedsKEqn ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "erf.rans_shear_stencil = log_law needs erf.rans_type = kEqn"
                 "erf.rans_type=None erf.les_type=Smagorinsky erf.Cs=0.1 erf.forest_canopy_tke=false 'erf.rans_shear_stencil=log_law central'")
  # no surface layer at zlo: no roughness length for the stencil
  add_test_abort(RANSShearStencil_NeedsSurfaceLayer ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "erf.rans_shear_stencil = log_law requires zlo.type = surface_layer"
                 "erf.use_fft=false zlo.type=SlipWall erf.dirichlet_k=false erf.init_tke_from_ustar=false erf.rans_shear_stencil=log_law")
  # immersed terrain: the nearest wall need not be the ground below the cell
  add_test_abort(RANSShearStencil_NoImmersedTerrain ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "erf.rans_shear_stencil = log_law is not available with erf.terrain_type = EB or"
                 "erf.use_fft=false erf.terrain_type=ImmersedForcing erf.rans_shear_stencil=log_law")
  # a moving mesh: the wall distance is that of the initial mesh while the heights move
  add_test_abort(RANSShearStencil_NoMovingMesh ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "erf.rans_shear_stencil = log_law is not available with erf.terrain_type = MovingFittedMesh"
                 "erf.use_fft=false erf.compressibility_type=FullyCompressible erf.terrain_type=MovingFittedMesh erf.rans_shear_stencil=log_law")
  # thin immersed bodies shorten the wall distance
  add_test_abort(RANSShearStencil_NoThinBodies ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat
                 inputs_neutral
                 "erf.rans_shear_stencil = log_law is not available with thin immersed bodies"
                 "erf.use_fft=false 'erf.zero_xflux_faces=(4,4,4)' erf.rans_shear_stencil=log_law")
  # One value for the hierarchy is meant for the kEqn levels: on a level without the closure
  # it is reset instead of refused, and the run then completes its step; the level also runs
  # a PBL scheme (MYNN25 on the neutral flat deck), which the cap refuses only where it is
  # still on. Unlike add_test_abort, the command requires both the reset message and the end
  # of step 1 in the log, so a run that prints the reset and stops afterwards (the PBL check
  # before the reset) fails. Covers a single entry and a list whose entries are all equal.
  function(add_test_rans_reset TEST_NAME CAP_OPTION RESET_MESSAGE)
    set(_rr_src ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Neutral_ABL_Flat)
    set(_rr_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${_rr_dir})
    file(GLOB _rr_files "${_rr_src}/*")
    file(COPY ${_rr_files} DESTINATION "${_rr_dir}/")
    if(ERF_ENABLE_MPI)
      set(_rr_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}")
    else()
      unset(_rr_mpi)
    endif()
    resolve_test_exe("" "erf_exec" _rr_exe)
    set(_rr_log "${_rr_dir}/${TEST_NAME}.log")
    add_test(${TEST_NAME} sh -c
      "${_rr_mpi} ${_rr_exe} ${_rr_dir}/inputs_neutral max_step=1 erf.plot_int_1=-1 erf.check_int=-1 amrex.call_addr2line=0 erf.use_fft=false erf.rans_type=None erf.pbl_type=MYNN25 erf.most.pblh_calc=MYNN25 ${CAP_OPTION} > ${_rr_log} 2>&1 && grep -q '${RESET_MESSAGE}' ${_rr_log} && grep -q 'Coarse STEP 1 ends' ${_rr_log}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS 1 WORKING_DIRECTORY "${_rr_dir}/" LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${_rr_log}")
  endfunction(add_test_rans_reset)
  add_test_rans_reset(RANSRealizability_SingleValueResetOnLESLevel "erf.rans_realizability=0.309"
                      "erf.rans_realizability reset to 0 on level 0")
  add_test_rans_reset(RANSRealizability_EqualListResetOnLESLevel "'erf.rans_realizability=0.309 0.309'"
                      "erf.rans_realizability reset to 0 on level 0")
  # the same for the long-tail stable mixing
  add_test_rans_reset(RANSLongTail_SingleValueResetOnLESLevel "erf.rans_long_tail_length=30"
                      "erf.rans_long_tail_length reset to 0 on level 0")
  add_test_rans_reset(RANSLongTail_EqualListResetOnLESLevel "'erf.rans_long_tail_length=30 30'"
                      "erf.rans_long_tail_length reset to 0 on level 0")
  # the same for the shear stencil of the closure: one value, reset where there is no closure
  add_test_rans_reset(RANSShearStencil_SingleValueResetOnLESLevel "erf.rans_shear_stencil=log_law"
                      "erf.rans_shear_stencil reset to central on level 0")
  # kEqn on level 0 only: the canopy terms would act on part of the hierarchy
  add_test_abort(ForestCanopyRANS_NeedsKEqnOnEveryLevel
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/PBLH_FinePatch PBLH_FinePatch.i
                 "needs erf.rans_type = kEqn on every"
                 "erf.forest_file=${_canopy_dir}/forest_uniform.txt erf.forest_canopy_tke=1 erf.rans_type=kEqn None erf.les_type=None Smagorinsky erf.Cs=0.1")
  add_test_abort(ForestCanopyRANS_AllZeroCoefficients ${_canopy_dir} ForestCanopyRANS_Uniform.i
                 "would change nothing"
                 "erf.forest_canopy_beta_p=0 erf.forest_canopy_beta_d=0 erf.forest_canopy_length_alpha=0")
endif()

# Thin-body projection (project_velocity_tb) with two corrector passes and dt = 0.025:
# the stored gradient gradp (dpdx, dpdy, dpdz) must equal the centered difference of the
# stored pressure increment pp_inc (pert_pres) in every interior cell. Before #4608 was
# fixed gradp kept only the last pass, and pp_inc took phi = dt * p without the 1/dt;
# both made the two differ by 65-100 % of the gradient. The 1e-8 tolerance is for
# double precision (the fixed code gives about 3e-16), so the test runs there only.
if(NOT WIN32 AND ERF_TEST_PYTHON AND ERF_PRECISION STREQUAL "DOUBLE")
  set(TEST_NAME ThinBody_GradP)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_thin_body_gradp.py ${CURRENT_TEST_BINARY_DIR}/plt00002")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
endif()

# Constant mass-flux control (erf.const_massflux_u, erf.const_massflux_v) with
# amrex.fpe_trap_invalid = 1. Without a mass flux the cross-sectional areas are zero, and
# the guarded divisions by them formed 0/0 in optimized Apple clang builds, which divided
# before testing the area: MassFlux_Off_TrapInvalid stopped with SIGILL at step 1 before
# the fix. MassFlux_X_Relaxation checks the relaxation of the integrated x mass flux
# against the closed form of the RK2 step (Tests/check_massflux_relaxation.py).
if(NOT WIN32)
  set(TEST_NAME MassFlux_Off_TrapInvalid)
  set(TEST_FILES_DIR "MassFlux_TrapInvalid")
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/MassFlux_TrapInvalid.i > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 300 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
  unset(TEST_FILES_DIR)
endif()

if(NOT WIN32 AND ERF_TEST_PYTHON)
  if(ERF_PRECISION STREQUAL "DOUBLE")
    set(_massflux_tol 1e-8)
  else()
    set(_massflux_tol 1e-4)
  endif()
  set(TEST_NAME MassFlux_X_Relaxation)
  set(TEST_FILES_DIR "MassFlux_TrapInvalid")
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/MassFlux_TrapInvalid.i max_step=3 erf.timestepping_type=RK2 erf.const_massflux_u=1.0 erf.const_massflux_layer_lo=0.2 erf.const_massflux_layer_hi=0.6 > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_massflux_relaxation.py ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log --dt 0.025 --steps 3 --tol ${_massflux_tol}")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 300 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
  unset(TEST_FILES_DIR)
  unset(_massflux_tol)
endif()

# erf.const_massflux_tau must be positive: the control divides by it
if(NOT WIN32)
  add_test_abort(MassFlux_TauZero_Abort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/MassFlux_TrapInvalid
                 MassFlux_TrapInvalid.i
                 "erf.const_massflux_tau must be > 0"
                 "erf.const_massflux_u=1.0 erf.const_massflux_tau=0")
endif()

# A localized mass source (erf.mass_source) in a closed box: the domain mass must grow by the
# mass injected, the tracer integral must equal it, and (where checked) rho*theta must grow by
# theta times it (Tests/check_mass_source.py). The cases: flat; over a hill on the terrain-fitted
# mesh (the source volume includes detJ; a cos^4 hill, flat where it meets the slip walls); on a
# stretched mesh; with grids split in z (boxes that do not reach the ground); a rate table (a
# ramp and a hold, which a source evaluated at the wrong stage time would not integrate); a fixed
# theta; no tracer; and with a refined patch coupled two-way that holds the whole region, none of
# it, all of it but aloft, or half of it (the composite source volume).
function(add_test_mass_source TEST_NAME RUNTIME_OPTIONS CHECK_OPTIONS)
    cmake_parse_arguments(ADD_TEST_MS "" "DECK" "" ${ARGN})
    if(NOT ADD_TEST_MS_DECK)
        set(ADD_TEST_MS_DECK MassSource.i)
    endif()
    if(ERF_PRECISION STREQUAL "DOUBLE")
        set(tol 1e-9)
    else()
        set(tol 1e-2)
    endif()
    set(TEST_FILES_DIR "MassSource")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(${TEST_NAME} sh -c
      "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_MS_DECK} ${RUNTIME_OPTIONS} > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_mass_source.py ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log ${CHECK_OPTIONS} --tol ${tol}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;conservation" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
endfunction(add_test_mass_source)

if(NOT WIN32 AND ERF_TEST_PYTHON)
  set(_ms_amr "amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.coupling_type=TwoWay")
  add_test_mass_source(MassSource_Flat "" "--rate 1.0e4 --theta 300.0")
  add_test_mass_source(MassSource_Hill
      "erf.terrain_type=StaticFittedMesh prob.custom_terrain_type=Cos4Hill prob.hmax=100.0 prob.L=100.0"
      "--rate 1.0e4")
  add_test_mass_source(MassSource_Stretched "erf.initial_dz=10.0 erf.grid_stretching_ratio=1.1" "--rate 1.0e4")
  add_test_mass_source(MassSource_SplitZ
      "amr.no_box_split_dir=-1 amr.max_grid_size_z=8 erf.timestepping_type=RK3_NoSubstepping erf.vert_implicit_fac=0 0 0 erf.fixed_dt=0.05 max_step=100"
      "--rate 1.0e4")
  add_test_mass_source(MassSource_RateTable "" "--expected 55000.0" DECK MassSource_RateTable.i)
  add_test_mass_source(MassSource_Theta "erf.mass_source.theta=280.0" "--rate 1.0e4 --theta 280.0")
  add_test_mass_source(MassSource_NoTracer "erf.mass_source.tracer=false" "--rate 1.0e4 --no-tracer")
  add_test_mass_source(MassSource_AMR
      "${_ms_amr} erf.box1.in_box_lo=250.0 250.0 0.0 erf.box1.in_box_hi=750.0 750.0 250.0" "--rate 1.0e4")
  add_test_mass_source(MassSource_AMR_Away
      "${_ms_amr} erf.box1.in_box_lo=0.0 0.0 0.0 erf.box1.in_box_hi=250.0 250.0 250.0" "--rate 1.0e4")
  add_test_mass_source(MassSource_AMR_Aloft
      "${_ms_amr} erf.box1.in_box_lo=250.0 250.0 250.0 erf.box1.in_box_hi=750.0 750.0 500.0" "--rate 1.0e4")
  add_test_mass_source(MassSource_AMR_Cut
      "${_ms_amr} erf.box1.in_box_lo=250.0 250.0 0.0 erf.box1.in_box_hi=500.0 750.0 250.0" "--rate 1.0e4")
  unset(_ms_amr)
endif()

# The anelastic projection would remove the injected mass, so ERF stops at start-up
if(NOT WIN32)
  add_test_abort(MassSource_Anelastic_Abort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/MassSource
                 MassSource.i
                 "erf.mass_source needs erf.compressibility_type = FullyCompressible"
                 "erf.compressibility_type=Anelastic")
endif()

#=============================================================================
# Moisture tags (erf.moisture_tags) on a rising moist bubble with MoistNoCondensation
# (Tests/test_files/MoistureTags), checked by Tests/check_moisture_tags.py at the last step:
#  - _Identity: one tag set labels all the initial water, so it must stay equal to each water
#    species, with WENO5 advection and eddy and molecular diffusion;
#  - _Partition: "init" labels the initial water and "box" the water of a box around the
#    bubble at every step; together they label all the water and must add up to it;
#  - _TwoLevel: the same on two levels with two-way coupling, both levels checked (the fine
#    tags are filled from the coarse in ratio form, MoistureTagInterp), and _TwoLevelImplicit
#    with the implicit vertical diffusion;
#  - _Restart: a restart must match the straight run (the tags are in the checkpoint).
# Each tag must stay within [0, q] everywhere.
#=============================================================================
function(add_test_moisture_tags TEST_NAME RUNTIME_OPTIONS CHECK_OPTIONS)
    cmake_parse_arguments(ADD_TEST_MT "" "DIR;PLOT" "" ${ARGN})
    if(NOT ADD_TEST_MT_DIR)
        set(ADD_TEST_MT_DIR MoistureTags)
    endif()
    if(NOT ADD_TEST_MT_PLOT)
        set(ADD_TEST_MT_PLOT plt00040)
    endif()
    set(TEST_FILES_DIR "${ADD_TEST_MT_DIR}")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(${TEST_NAME} sh -c
      "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_MT_DIR}.i ${RUNTIME_OPTIONS} > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_moisture_tags.py ${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_MT_PLOT} ${CHECK_OPTIONS}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;moisture-tags" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
endfunction(add_test_moisture_tags)

if(NOT WIN32 AND ERF_TEST_PYTHON)
  if(ERF_PRECISION STREQUAL "SINGLE")
    set(_mt_tol "--tol 1e-5")
  else()
    set(_mt_tol "--tol 1e-12")
  endif()
  add_test_moisture_tags(MoistureTags_Identity
      "erf.moisture_tags.names=all erf.moisture_tags.all.initial=true 'erf.plot_vars_1=density qv qc tr_qv_all tr_qc_all'"
      "--species qv qc --tags all --complete --nonzero all ${_mt_tol}")
  add_test_moisture_tags(MoistureTags_Partition ""
      "--species qv qc --tags init box --complete --nonzero init box ${_mt_tol}")
  add_test_moisture_tags(MoistureTags_TwoLevel
      "amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo=6000.0 0.0 0.0' 'erf.box1.in_box_hi=14000.0 1250.0 5000.0'"
      "--species qv qc --tags init box --complete --nonzero init box ${_mt_tol}")
  add_test_moisture_tags(MoistureTags_TwoLevelImplicit
      "amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo=6000.0 0.0 0.0' 'erf.box1.in_box_hi=14000.0 1250.0 5000.0' 'erf.vert_implicit_fac=1.0 1.0 1.0'"
      "--species qv qc --tags init box --complete --nonzero init box ${_mt_tol}")

  # Kessler moves the tagged water between vapor, cloud water and rain, and the tagged rain
  # falls with the rain. The moist base state is saturated, so rain forms everywhere within
  # twenty steps; by step 150 it falls through air dry enough to take no cloud water, where
  # it evaporates. _TwoLevel has a fine patch off the ground and below the top, so rain
  # falls in through the patch's top and out through its bottom. Each tag set keeps its
  # share of the rain that reaches the ground (--accum).
  set(_mt_kessler_vars "'erf.plot_vars_1=density theta qv qc qrain tr_qv_init tr_qc_init tr_qr_init tr_qv_box tr_qc_box tr_qr_box rain_accum tr_rain_accum_init tr_rain_accum_box'")
  add_test_moisture_tags(MoistureTags_Kessler
      "erf.moisture_model=Kessler max_step=200 erf.plot_int_1=200 ${_mt_kessler_vars}"
      "--species qv qc qr --tags init box --accum rain_accum --complete --nonzero init box ${_mt_tol}" PLOT plt00200)
  add_test_moisture_tags(MoistureTags_Kessler_TwoLevel
      "erf.moisture_model=Kessler ${_mt_kessler_vars} amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo=6000.0 0.0 1000.0' 'erf.box1.in_box_hi=14000.0 1250.0 5000.0'"
      "--species qv qc qr --tags init box --accum rain_accum --complete --nonzero init box ${_mt_tol}")
  add_test_moisture_tags(MoistureTags_Kessler_NoRain
      "erf.moisture_model=Kessler_NoRain"
      "--species qv qc --tags init box --complete --nonzero init box ${_mt_tol}")

  # WSM6 moves the tagged water through its cold- and warm-cloud processes, and the tagged
  # ice, rain, snow and graupel fall with them; each tag set keeps its share of what reaches
  # the ground (here rain alone: the snow and graupel melt on the way down). _TwoLevelGround
  # has a fine patch on the ground, whose shares are averaged down with the accumulations. The upper half of the bubble is below
  # freezing, so all six species form. Its many transfers per step add up more round-off
  # than Kessler's four, hence the looser tolerance. The deck's boxes split each column in
  # z, so WSM6 runs on its gathered columns; _Columns has boxes that span them.
  if(ERF_PRECISION STREQUAL "SINGLE")
    set(_mt_wsm6_tol "--tol 1e-5")
  else()
    set(_mt_wsm6_tol "--tol 1e-11")
  endif()
  set(_mt_wsm6_vars "'erf.plot_vars_1=density theta qv qc qi qrain qsnow qgraup tr_qv_init tr_qc_init tr_qi_init tr_qr_init tr_qs_init tr_qg_init tr_qv_box tr_qc_box tr_qi_box tr_qr_box tr_qs_box tr_qg_box rain_accum snow_accum graupel_accum precip_accum tr_rain_accum_init tr_snow_accum_init tr_graupel_accum_init tr_precip_accum_init tr_rain_accum_box tr_snow_accum_box tr_graupel_accum_box tr_precip_accum_box'")
  set(_mt_wsm6_check "--species qv qc qi qr qs qg --tags init box --accum rain_accum snow_accum graupel_accum precip_accum --complete --nonzero init box ${_mt_wsm6_tol}")
  add_test_moisture_tags(MoistureTags_WSM6
      "erf.moisture_model=WSM6 max_step=200 erf.plot_int_1=200 ${_mt_wsm6_vars}"
      "${_mt_wsm6_check}" PLOT plt00200)
  add_test_moisture_tags(MoistureTags_WSM6_Columns
      "erf.moisture_model=WSM6 'amr.max_grid_size=32 4 32' ${_mt_wsm6_vars}"
      "${_mt_wsm6_check}")
  add_test_moisture_tags(MoistureTags_WSM6_TwoLevel
      "erf.moisture_model=WSM6 ${_mt_wsm6_vars} amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo=6000.0 0.0 1000.0' 'erf.box1.in_box_hi=14000.0 1250.0 5000.0'"
      "${_mt_wsm6_check}")
  add_test_moisture_tags(MoistureTags_WSM6_TwoLevelGround
      "erf.moisture_model=WSM6 ${_mt_wsm6_vars} amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo=6000.0 0.0 0.0' 'erf.box1.in_box_hi=14000.0 1250.0 5000.0'"
      "${_mt_wsm6_check}")

  # Evaporation from the surface (Tests/test_files/MoistureTagsSurface): a boundary layer over
  # a MOST surface that evaporates at a fixed rate. "sfc" labels the evaporation from all of it; _Boxes splits
  # the surface between "west" and "east"; _Water and _Land label the evaporation over water
  # and over land separately, with erf.is_land making the surface all water or all land; _Dew has the
  # vapor flux reversed, so each tag gives up its share;
  # _Implicit uses the implicit vertical diffusion; _TwoLevel has a fine level on the surface.
  set(_sfc "MoistureTagsSurface")
  add_test_moisture_tags(MoistureTagsSurface_Partition ""
      "--species qv --tags init sfc --complete --nonzero init sfc ${_mt_tol}" DIR ${_sfc})
  add_test_moisture_tags(MoistureTagsSurface_Boxes
      "erf.moisture_tags.names=init west east erf.moisture_tags.west.surface_boxes=0.0 0.0 320.0 640.0 erf.moisture_tags.east.surface_boxes=320.0 0.0 640.0 640.0 'erf.plot_vars_1=qv tr_qv_init tr_qv_west tr_qv_east'"
      "--species qv --tags init west east --complete --nonzero init west east ${_mt_tol}" DIR ${_sfc})
  add_test_moisture_tags(MoistureTagsSurface_Water
      "erf.is_land=0 erf.moisture_tags.names=init land lake erf.moisture_tags.land.surface=land erf.moisture_tags.lake.surface=water 'erf.plot_vars_1=qv tr_qv_init tr_qv_land tr_qv_lake'"
      "--species qv --tags init land lake --complete --nonzero init lake --zero land ${_mt_tol}" DIR ${_sfc})
  add_test_moisture_tags(MoistureTagsSurface_Land
      "erf.is_land=1 erf.moisture_tags.names=init land lake erf.moisture_tags.land.surface=land erf.moisture_tags.lake.surface=water 'erf.plot_vars_1=qv tr_qv_init tr_qv_land tr_qv_lake'"
      "--species qv --tags init land lake --complete --nonzero init land --zero lake ${_mt_tol}" DIR ${_sfc})
  add_test_moisture_tags(MoistureTagsSurface_Dew
      "erf.most.surf_moist_flux=-2.0e-4 erf.moisture_tags.names=init box erf.moisture_tags.box.source_boxes=0.0 0.0 0.0 320.0 640.0 40.0 'erf.plot_vars_1=qv tr_qv_init tr_qv_box'"
      "--species qv --tags init box --complete --nonzero init box ${_mt_tol}" DIR ${_sfc})
  add_test_moisture_tags(MoistureTagsSurface_Implicit "'erf.vert_implicit_fac=1.0 1.0 1.0'"
      "--species qv --tags init sfc --complete --nonzero init sfc ${_mt_tol}" DIR ${_sfc})
  add_test_moisture_tags(MoistureTagsSurface_TwoLevel
      "amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo=160.0 160.0 0.0' 'erf.box1.in_box_hi=480.0 480.0 120.0'"
      "--species qv --tags init sfc --complete --nonzero init sfc ${_mt_tol}" DIR ${_sfc})
  unset(_sfc)
  unset(_mt_tol)
endif()
add_test_restart_parity(MoistureTags_Restart MoistureTags 20 40)
add_test_restart_parity(MoistureTags_Kessler_Restart MoistureTags 20 40
                        COMMON_OPTIONS "erf.moisture_model=Kessler 'erf.plot_vars_1=qv qc qrain tr_qv_init tr_qr_box rain_accum tr_rain_accum_init tr_rain_accum_box'")
add_test_restart_parity(MoistureTags_WSM6_Restart MoistureTags 20 40
                        COMMON_OPTIONS "erf.moisture_model=WSM6 'erf.plot_vars_1=qv qc qrain qsnow tr_qv_init tr_qs_box rain_accum precip_accum tr_rain_accum_init tr_precip_accum_box'")
add_test_restart_parity(MoistureTagsSurface_Restart MoistureTagsSurface 20 40)

# The other microphysics schemes do not move tagged water between species yet
if(NOT WIN32)
  add_test_abort(MoistureTags_SAM_Abort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/MoistureTags
                 MoistureTags.i
                 "erf.moisture_tags works only with erf.moisture_model = MoistNoCondensation, Kessler, Kessler_NoRain or WSM6"
                 "erf.moisture_model=SAM")
endif()
# A surface source needs the surface layer that gives the evaporation
if(NOT WIN32)
  add_test_abort(MoistureTagsSurface_NoSurfaceLayer_Abort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/MoistureTagsSurface
                 MoistureTagsSurface.i
                 "needs zlo.type = \"surface_layer\", which gives the evaporation it labels"
                 "zlo.type=SlipWall")
endif()

# A domain that is periodic in z cannot hold a hydrostatic base state, so gravity stops the run at
# start-up; and a fully compressible run that the dycore would treat as periodic in z cannot use
# the acoustic substeps, whose implicit vertical solve holds w fixed at the bottom and top faces
if(NOT WIN32)
  add_test_abort(PeriodicZ_GravityAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TriplyPeriodicAnelastic
                 TriplyPeriodicAnelastic.i
                 "A domain that is periodic in z needs erf.use_gravity = false"
                 "erf.use_gravity=true")
  add_test_abort(PeriodicZ_CompressibleSubstepAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TriplyPeriodicAnelastic
                 TriplyPeriodicAnelastic.i
                 "A fully compressible level that is periodic in z needs erf.timestepping_type = RK3_NoSubstepping"
                 "erf.compressibility_type=FullyCompressible erf.timestepping_type=RK3_ImplicitSubstep amr.no_box_split_dir=2")
endif()

# The projection on a stretched mesh that is periodic in z has no solver: it stops with the same
# message with and without FFT, rather than the AMReX assertion of the hybrid FFT solver or a
# request to rebuild with FFT (erf-model/ERF#4281)
if(NOT WIN32)
  add_test_abort(Anelastic_StretchedPeriodicZ
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Anelastic_StretchedPeriodicZ
                 Anelastic_StretchedPeriodicZ.i
                 "on a stretched mesh .* needs a non-periodic z direction"
                 "")
endif()

# Geostrophic wind from erf.abl_geo_wind_table (#4605, #4606). GeoWindTable_TwoLevel starts at
# rest under Ug = 2 + z/100, Vg = 0, on two levels with level 1 refined in z: after one step
# v = f dt Ug(z) in every cell of both levels. Level 1 used to read level 0's z levels, past
# their end when refined in z (the run stopped with a signal). The three tables that follow
# stop at start-up: no rows, a row with two numbers, and heights that do not increase.
set(_geo_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/GeoWindTable_TwoLevel)
# 1.7e-9 in double precision; float round-off of v ~ 1e-4 m/s is about 1e-6 relative
if(ERF_PRECISION STREQUAL "SINGLE")
  set(_geo_tol 1.0e-4)
else()
  set(_geo_tol 1.0e-6)
endif()
if(NOT WIN32 AND ERF_TEST_PYTHON)
  set(TEST_NAME GeoWindTable_TwoLevel)
  setup_test()
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_geowind_profile.py ${CURRENT_TEST_BINARY_DIR}/plt00001 --tol ${_geo_tol}")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  # The same with the bottom at z = 200 m: the z levels start at geometry.prob_lo[2] on a
  # constant-dz mesh too (#4445), so the table must be read at them, not 200 m above them
  set(_geo_test ${TEST_NAME})
  set(TEST_NAME GeoWindTable_TwoLevel_ProbLoZ)
  set(TEST_FILES_DIR ${_geo_test})
  setup_test()
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${_geo_test}.i 'geometry.prob_lo=0 0 200' 'geometry.prob_extent=800 800 800' > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_geowind_profile.py ${CURRENT_TEST_BINARY_DIR}/plt00001 --tol ${_geo_tol}")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_FILES_DIR)
  unset(_geo_test)
  unset(TEST_NAME)
endif()
if(NOT WIN32)
  add_test_abort(GeoWindTable_Empty ${_geo_dir} GeoWindTable_TwoLevel.i
                 "has no z Ug Vg rows" "amr.max_level=0 erf.abl_geo_wind_table=geo_wind_table_empty")
  add_test_abort(GeoWindTable_ShortRow ${_geo_dir} GeoWindTable_TwoLevel.i
                 "line 2 of geo_wind_table_short_row .* does not hold exactly three numbers"
                 "amr.max_level=0 erf.abl_geo_wind_table=geo_wind_table_short_row")
  add_test_abort(GeoWindTable_Decreasing ${_geo_dir} GeoWindTable_TwoLevel.i
                 "must increase; see line 3" "amr.max_level=0 erf.abl_geo_wind_table=geo_wind_table_decreasing")
endif()

if(ERF_ENABLE_MPI AND NOT WIN32)
  # A shallow nest -- a fine level that stops below the domain top -- has no complete
  # column, so the sweep cannot run on it. That is a supported configuration, not an
  # error: advance_radiation interpolates the level's heating rates and fluxes from its
  # parent, the same route RRTMGP takes for a nested patch. Same deck as the two-level
  # case with the grid guarantee switched off, so the patch really is shallow (it comes
  # out as k = 0..7 of a 32-cell domain). The checker detects the nested level from the
  # data and asserts what remains meaningful there -- finite, non-negative, and not
  # identically zero, which is exactly what fails if the interpolation never happened.
  add_test_two_stream_radiation(TwoStream_NestedPatch "plt00002"
                                CHECK_LEVELS 0 1
                                DIAG_LEVELS 0)

  # The prognostic surface energy balance now runs on a refined hierarchy: every level
  # evolves its own force-restore surface temperature, and ERF averages t_sfc and q_sfc
  # down so the levels agree about the ground they share. (This replaces the abort test for
  # the old single-level restriction, which this branch lifts.)
  #
  # The parity checker asserts the relation average_down establishes exactly -- a coarse
  # cell holds the mean of the fine cells above it -- so its tolerance is a round-off
  # bound. Dropping the average-down moves the worst cell to ~3e-5 K, four orders of
  # magnitude above it, from the first output onward. Domain means would NOT catch this:
  # average_down is mean-preserving, so the two levels' means agree either way.
  if(ERF_TEST_PYTHON)
    add_test_two_stream_radiation(TwoStream_PrognosticSEBMultiLevel "plt00006"
                                  CHECK_LEVELS 0 1
                                  SEB_PARITY_PLOTFILE "plt2d00006")
  endif()

  # The complement of the case above: a SHALLOW nest, whose boxes do not span the domain
  # in z, over half of the domain in x. The nest does not sweep; its surface energy
  # balance runs on the parent's downwelling fluxes at the ground with its own albedo,
  # emissivity and skin (ERF::fill_seb_nest_forcing, seb_nest_net_radiation), and its
  # skin is averaged down. The case is horizontally uniform, so the checker asserts the
  # level-1 skin matches the uncovered level-0 skin to 1 % of its change from
  # erf.rad_t_sfc. A frozen nest misses by the whole change. Level 1 has no CSV row: the
  # nest has no TOA fluxes to report.
  if(ERF_TEST_PYTHON)
    add_test_two_stream_radiation(TwoStream_PrognosticSEBShallowNest "plt00006"
                                  CHECK_LEVELS 0
                                  DIAG_LEVELS 0
                                  SEB_PARITY_PLOTFILE "plt2d00006"
                                  SEB_NEST_LIKE_UNCOVERED "300.0")
  endif()

  # The same shallow nest with the zlo surface layer coupled both ways to the balance
  # (erf.radiation.seb_surface_layer_uses_skin = true). The nest runs its own ground
  # balance, so ERF::set_surface_layer_skin hands its skin to its surface layer. The
  # checker asserts, on the nest and on the uncovered coarse cells, that the surface
  # layer's t_surf is the skin of the step before as a potential temperature,
  # T_s (p0 / p_sfc)^(R_d/c_p), to 1e-6 relative (a correct run matches to round-off).
  # It also runs the nest-follows-uncovered check of the case above. With the
  # seb_balance_runs(lev) branch of set_surface_layer_skin forced false, both levels'
  # surface layers keep erf.most.pot_surf_temp and t_surf misses by 6.4e-3; the
  # nest-follows-uncovered check alone passes then, since both levels stay uncoupled
  # alike. Uncoupling only the nest fails both checks. Outputs every step, no subcycling.
  if(ERF_TEST_PYTHON)
    add_test_two_stream_radiation(TwoStream_PrognosticSEBShallowNestSurfaceLayer "plt00006"
                                  CHECK_LEVELS 0
                                  DIAG_LEVELS 0
                                  SEB_PARITY_PLOTFILE "plt2d00006"
                                  SEB_NEST_LIKE_UNCOVERED "299.0"
                                  SEB_SKIN_TO_SURFACE_LAYER_FROM "plt2d00005"
                                  SEB_MOST_SURF_TEMP "301.5")  # = erf.most.pot_surf_temp in the deck; checked at configure time
  endif()

  # A level created MID-RUN must start from the surface its parent has reached.
  # TwoStream_PrognosticSEBMultiLevel cannot see that: its fine level exists from t = 0, when
  # both levels are uniform at erf.rad_t_sfc and interpolating from the parent is a no-op.
  # Here the tagging switches on only after level 0 has run alone for 10 steps, so the regrid
  # at step 11 builds level 1 over a surface that has drifted ~0.08 K. The checker asserts
  # level 1 averages to the parent's surface extrapolated one step on, to a quarter of one
  # step's change; without ERF::fill_seb_from_coarse at level creation it misses by the whole
  # drift (7.9e-2 against a 2.0e-3 tolerance, where the transfer gives 7.9e-5).
  #
  # The runner's 1-rank vs 2-rank comparison matters here too: it is what showed the
  # interpolation reading a periodic halo that fill_seb_from_coarse had clamped, which left
  # the new level's edge columns dependent on the box layout.
  if(ERF_TEST_PYTHON)
    add_test_two_stream_radiation(TwoStream_PrognosticSEBLateLevel "plt00011"
                                  CHECK_LEVELS 0 1
                                  SEB_PARITY_PLOTFILE "plt2d00011"
                                  SEB_CREATED_FROM "plt2d00000" "plt2d00009" "plt2d00010")
  endif()

  # A regrid that MOVES an existing fine level must keep the surface it has evolved. The
  # cases above tag a fixed region, so the fine BoxArray never changes and RemakeLevel never
  # runs. Here the refinement box moves at step 11, keeping fine x-cells 4-7, adding 8-11 and
  # dropping 0-3. The checker asserts the kept cells carry on from the fine surface (block
  # means and sub-coarse deviations, each extrapolated one step) and the added cells start
  # from the parent. Each piece of RemakeLevel's restore fails its own assertion when
  # removed: the whole block (means off by 7.9e-2 against 2.0e-3), only the copy of the
  # retained values (deviations off by 2.2e-4 against 3.8e-5), only the interpolation from
  # the parent (added cells off by 7.9e-2 against 2.0e-3). The correct run sits at 7e-6,
  # 3e-6 and 4e-5.
  if(ERF_TEST_PYTHON)
    add_test_two_stream_radiation(TwoStream_PrognosticSEBRegrid "plt00011"
                                  CHECK_LEVELS 0 1
                                  SEB_PARITY_PLOTFILE "plt2d00011"
                                  SEB_REGRIDDED_FROM "plt2d00000" "plt2d00009" "plt2d00010")
  endif()

  # The force-restore surface state is checkpointed per level. A level whose copy is
  # never written, or is written and never read back, restarts from the erf.rad_t_sfc
  # scalar instead of the surface the run had reached -- and nothing in the 3D plotfile
  # would show it, because the 3D plotfile carries no surface fields. So this case
  # selects the surface state as 2D output and compares plt2d as well as plt; without
  # PLT2DFILE the check would pass on a surface temperature that reset to its default.
  add_test_restart_parity(TwoStream_PrognosticSEB_Restart TwoStream_PrognosticSEBRestart 3 6
                          PLT2DFILE "plt2d00006")

  # The same across a restart that re-makes the level-0 grids (issue 4225): the
  # force-restore state is read on the checkpoint's grids and redistributed onto the
  # restart's. One rank for the checkpoint and two for the restart reaches the automatic
  # branch; REQUIRE_LEVEL0_REMAKE holds it to having regridded.
  if(ERF_ENABLE_MPI AND NOT WIN32)
    add_test_restart_parity(TwoStream_PrognosticSEB_RegridOnRestart TwoStream_PrognosticSEBRestart 3 6
                            PLT2DFILE "plt2d00006"
                            CHK_NRANKS 1 RESTART_NRANKS 2
                            ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE)
  endif()

  # The prognostic surface energy balance must remove from the ground the sensible and
  # latent heat the surface layer puts into the air. The deck runs twice, with
  # erf.radiation.seb_turbulent_flux_source = surface_layer and = defaults; the checker
  # asserts the balance's seb_hfx/seb_lh equal the surface layer's sensible_heat_flux/
  # latent_heat_flux at every step (to 1e-10 relative, with |H| and |LE| above 1 W/m^2),
  # that the defaults leg keeps the constants, and that the skin ends cooler by
  # sum(dt (H + LE)) / C_s to 5 %. With the balance reading the defaults in both legs
  # (the behavior before this test) seb_hfx is 0 against a sensible_heat_flux of tens
  # of W/m^2, and the two skins agree.
  if(ERF_TEST_PYTHON)
    add_test_two_stream_seb_flux_source(TwoStream_SEBSurfaceLayerFluxes)
    # The same on two levels over a ridge, level 1 created at step 7 over the middle half:
    # every level and column checked, with per-column surface-layer fluxes (H spread
    # across the coarse columns at least 0.5 W/m^2, so the columns are told apart). No
    # subcycling, so a 0.5 s step keeps the fine level's acoustic substeps stable.
    add_test_two_stream_seb_flux_source(TwoStream_SEBSurfaceLayerFluxesMultiLevel
                                        DT 0.5
                                        CHECKER_OPTIONS "--multilevel --min-spread 0.5")
    # The same deck with the soil moisture coupled as well: the surface mixing ratio blends
    # q_sat and the air's by beta, vegetation lowers the evaporation, and the balance's soil
    # loses the water the air gains.
    add_test_two_stream_seb_moisture(TwoStream_SEBSoilMoisture)
    # The same deck with the force-restore hydrology: rain in, runoff, the deep reservoir,
    # drainage and the deep temperature, across a restart and on two levels.
    add_test_two_stream_seb_hydrology(TwoStream_SEBHydrology)
    # The surface heat capacity of each column from its soil and its deep water.
    add_test_two_stream_seb_soil_heat_capacity(TwoStream_SEBSoilHeatCapacity)
    # The ground's albedo from the soil water and the sun
    add_test_two_stream_seb_albedo(TwoStream_SEBAlbedo)
    # C1 of the surface soil water of each column from its soil and its surface water.
    add_test_two_stream_seb_soil_c1(TwoStream_SEBSoilC1)
    # The terrain's shadow and the slope on the force-restore ground.
    add_test_two_stream_seb_terrain_shading(TwoStream_SEBTerrainShading)
    # The leaf area index of the canopy at the model date.
    add_test_two_stream_seb_leaf_area_date(TwoStream_SEBLeafAreaDate)
    # The force-restore snow layer on its own deck: no snow, melting, melting away, across a
    # restart and on two levels.
    add_test_two_stream_seb_snow(TwoStream_SEBSnow)
    # The snow-covered part of a column sublimating at the potential rate: against the form
    # without the input, the limit of the snow there is, frost, a moist soil, the canopy
    # masking, across a restart and on two levels.
    add_test_two_stream_seb_snow_sublimation(TwoStream_SEBSnowSublimation)
    # The water on the leaves: interception of rain, dew, evaporation from wet leaves and
    # drip, across a restart and on two levels.
    add_test_two_stream_seb_canopy_water(TwoStream_SEBCanopyWater)
    # The force-restore soil ice on its own deck: freezing, the depth limit, melting, no ice,
    # under snow, under a canopy and with drainage, across a restart and on two levels.
    add_test_two_stream_seb_soil_ice(TwoStream_SEBSoilIce)
    # The balance over water: the state is held and the sweep takes the sea surface
    # temperature. With the balance run on every column (the behavior before this test) the
    # water run's skin moves and the two runs' net longwave agree at step 1.
    add_test_two_stream_seb_land_mask(TwoStream_SEBLandMask)
  endif()

  # Two-stream radiation feeding Noah-MP on two levels (see the function above). Noah-MP
  # needs a parallel NetCDF build, which no CI job has, so this runs where one exists.
  if(ERF_ENABLE_NOAHMP AND ERF_TEST_PYTHON)
    add_test_two_stream_noahmp_levels(TwoStream_NoahMPLevels)
  endif()

  # With seb_turbulent_flux_source = surface_layer (the default) the balance takes H from
  # the surface layer wherever its flux field exists -- including an adiabatic surface layer,
  # whose flux is zero -- so a nonzero erf.radiation.seb_hfx_default in the deck is not used.
  # That must be said at start-up rather than happen silently. One step of the deck above.
  add_test_abort(TwoStream_SEBDefaultReplacedWarning
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_hfx_default = 10 is not used"
                 "erf.radiation.seb_hfx_default=10")

  # Each start-up check of erf.radiation.seb_heat_capacity_from_soil_water stops the
  # run with its own message: one step of a deck that reaches it.
  set(_shc erf.radiation.seb_heat_capacity_from_soil_water=true)
  add_test_abort(TwoStream_SEBSoilHeatCapacityAbortNeedsPrognostic
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_heat_capacity_from_soil_water = true needs erf.radiation.seb_prognostic_enable"
                 "${_shc} erf.radiation.seb_prognostic_enable=false")
  add_test_abort(TwoStream_SEBSoilHeatCapacityAbortNeedsSoilType
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_heat_capacity_from_soil_water = true needs erf.radiation.seb_soil_type"
                 "${_shc}")
  add_test_abort(TwoStream_SEBSoilHeatCapacityAbortNeedsDeep
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_heat_capacity_from_soil_water = true needs erf.radiation.seb_deep_prognostic_enable"
                 "${_shc} erf.radiation.seb_soil_type=6")
  add_test_abort(TwoStream_SEBSoilHeatCapacityAbortGiven
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilHeatCapacity
                 TwoStream_SEBSoilHeatCapacity.i
                 "do not give erf.radiation.seb_surface_heat_capacity as well"
                 "erf.radiation.seb_surface_heat_capacity=1.0e5")
  add_test_abort(TwoStream_SEBSoilHeatCapacityAbortSnow
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilHeatCapacity
                 TwoStream_SEBSoilHeatCapacity.i
                 "seb_heat_capacity_from_soil_water = true cannot be used with erf.radiation.seb_snow_enable"
                 "erf.radiation.seb_snow_enable=true")
  add_test_abort(TwoStream_SEBSoilHeatCapacityAbortSoilIce
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilHeatCapacity
                 TwoStream_SEBSoilHeatCapacity.i
                 "seb_heat_capacity_from_soil_water = true cannot be used with erf.radiation.seb_soil_freezing_enable"
                 "erf.radiation.seb_soil_freezing_enable=true")

  # Each start-up check of erf.radiation.seb_albedo_saturated and seb_albedo_sun_angle stops
  # the run with its own message; the Note tests look for the NOTEs of a run that goes on.
  add_test_abort(TwoStream_SEBAlbedoAbortNeedsPrognostic
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "seb_albedo_saturated needs erf.radiation.seb_prognostic_enable"
                 "erf.radiation.seb_prognostic_enable=false")
  add_test_abort(TwoStream_SEBAlbedoAbortNeedsFluxes
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "seb_albedo_saturated needs erf.radiation.seb_use_radiation_fluxes"
                 "erf.radiation.seb_use_radiation_fluxes=false")
  add_test_abort(TwoStream_SEBAlbedoAbortDiffuse
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "surface_albedo_sw_diffuse cannot be given with erf.radiation.seb_albedo_saturated"
                 "erf.radiation.surface_albedo_sw_diffuse=0.2")
  add_test_abort(TwoStream_SEBAlbedoAbortSaturatedAboveDry
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "seb_albedo_saturated must be in .0, surface_albedo_sw."
                 "erf.radiation.seb_albedo_saturated=0.25")
  add_test_abort(TwoStream_SEBAlbedoAbortSaturatedNegative
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "seb_albedo_saturated must be in .0, surface_albedo_sw."
                 "erf.radiation.seb_albedo_saturated=-0.1")
  add_test_abort(TwoStream_SEBAlbedoAbortMap
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "seb_albedo_saturated cannot be used with erf.radiation.seb_albedo_from_file"
                 "erf.radiation.seb_albedo_from_file=true")
  add_test_abort(TwoStream_SEBAlbedoAbortNoShortwave
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "seb_albedo_saturated needs the two-stream shortwave"
                 "erf.radiation.sw_enabled=false")
  add_test_abort(TwoStream_SEBAlbedoAbortTooBright
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "must be at most 1/2.14 = 0.467"
                 "erf.radiation.surface_albedo_sw=0.47")
  add_test_abort(TwoStream_SEBAlbedoAbortDryOutOfReachNote
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "Noah-MP.s soil albedo rises at most 0.11 above it"
                 "erf.radiation.surface_albedo_sw=0.30")
  add_test_abort(TwoStream_SEBAlbedoAbortSunNotSelected
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_albedo_sun_angle = true needs the force-restore ground"
                 "erf.radiation.seb_albedo_sun_angle=true erf.radiation_model=None")
  add_test_abort(TwoStream_SEBAlbedoAbortWetNotSelected
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_albedo_saturated needs the force-restore ground"
                 "erf.radiation.seb_albedo_saturated=0.15 erf.radiation_model=None")
  add_test_abort(TwoStream_SEBAlbedoAbortSunNeedsPrognostic
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_albedo_sun_angle = true needs erf.radiation.seb_prognostic_enable"
                 "erf.radiation.seb_albedo_sun_angle=true erf.radiation.seb_prognostic_enable=false")
  add_test_abort(TwoStream_SEBAlbedoAbortNoWaterNote
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBAlbedo
                 TwoStream_SEBAlbedo.i
                 "the soil starts without water"
                 "erf.radiation.seb_q_sfc_default=0.0 erf.radiation.seb_q_deep_default=0.0")
  add_test_abort(TwoStream_SEBAlbedoAbortSunOnSlope
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBTerrainShading
                 TwoStream_SEBTerrainShading.i
                 "seb_albedo_sun_angle = true cannot be used with erf.slope_rad"
                 "erf.slope_rad=true erf.radiation.seb_albedo_sun_angle=true erf.radiation.surface_albedo_sw_diffuse=-1.0")

  # Each start-up check of erf.radiation.seb_moisture_c1_from_soil and
  # erf.radiation.seb_leaf_area_index_follows_date stops the run with its own message.
  set(_c1 erf.radiation.seb_moisture_c1_from_soil=true)
  add_test_abort(TwoStream_SEBSoilC1AbortNeedsPrognostic
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_moisture_c1_from_soil = true needs erf.radiation.seb_prognostic_enable"
                 "${_c1} erf.radiation.seb_prognostic_enable=false")
  add_test_abort(TwoStream_SEBSoilC1AbortNeedsSoilType
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_moisture_c1_from_soil = true needs erf.radiation.seb_soil_type"
                 "${_c1}")
  add_test_abort(TwoStream_SEBSoilC1AbortNoTexture
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilC1
                 TwoStream_SEBSoilC1.i
                 "seb_soil_type = 5 has no texture in Noilhan and Planton"
                 "erf.radiation.seb_soil_type=5")
  add_test_abort(TwoStream_SEBSoilC1AbortSoilIce
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilC1
                 TwoStream_SEBSoilC1.i
                 "seb_moisture_c1_from_soil = true cannot be used with erf.radiation.seb_soil_freezing_enable"
                 "erf.radiation.seb_soil_freezing_enable=true")
  set(_topo "erf.topo_shading=true erf.slope_rad=true")
  add_test_abort(TwoStream_SEBTerrainShadingAbortBuildings
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBTerrainShading
                 TwoStream_SEBTerrainShading.i
                 "erf.if_building_shading = true cannot be used with the force-restore ground"
                 "${_topo} erf.if_building_shading=true")
  add_test_abort(TwoStream_SEBTerrainShadingAbortNoRadiationFluxes
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBTerrainShading
                 TwoStream_SEBTerrainShading.i
                 "needs erf.radiation.seb_use_radiation_fluxes = true"
                 "${_topo} erf.radiation.seb_use_radiation_fluxes=false")
  add_test_abort(TwoStream_SEBTerrainShadingAbortNoShortwave
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBTerrainShading
                 TwoStream_SEBTerrainShading.i
                 "needs erf.radiation.sw_enabled = true"
                 "${_topo} erf.radiation.sw_enabled=false")
  # A nest on the ground that stops below the domain top (in_box_hi has a z bound) takes
  # its parent's radiation: refused when the level is made, before the first step. No
  # PBL scheme: it needs refinement boxes that span the column.
  add_test_abort(TwoStream_SEBTerrainShadingAbortShallowNest
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBTerrainShading
                 TwoStream_SEBTerrainShading.i
                 "level 1 is refused when it is made"
                 "${_topo} erf.pbl_type=None amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 erf.refinement_indicators=patch erf.patch.max_level=1 erf.patch.in_box_lo=200.0 0.0 0.0 erf.patch.in_box_hi=600.0 200.0 200.0")
  add_test_abort(TwoStream_SEBSoilC1AbortLandSurfaceModel
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilC1
                 TwoStream_SEBSoilC1.i
                 "seb_moisture_c1_from_soil acts on the two-stream"
                 "erf.land_surface_model=SLM slm.nsoil=2 \"slm.soil_dz=0.1 0.4\" slm.sw0=0.6 slm.st0=300 slm.clay0=13 slm.sand0=17")
  set(_lai erf.radiation.seb_leaf_area_index_follows_date=true)
  add_test_abort(TwoStream_SEBLeafAreaDateAbortGiven
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBLeafAreaDate
                 TwoStream_SEBLeafAreaDate.i
                 "do not give erf.radiation.seb_leaf_area_index as well"
                 "erf.radiation.seb_leaf_area_index=2.0")
  add_test_abort(TwoStream_SEBLeafAreaDateAbortNeedsVegetation
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_leaf_area_index_follows_date = true needs erf.radiation.seb_vegetation_type"
                 "${_lai}")
  add_test_abort(TwoStream_SEBLeafAreaDateAbortNeedsDate
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBLeafAreaDate
                 TwoStream_SEBLeafAreaDate.i
                 "seb_leaf_area_index_follows_date = true needs a valid start_datetime"
                 "\"start_datetime=2026-13-01 00:00:00\"")

  add_test_abort(TwoStream_SEBStomatalResistanceAbortValue
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBLeafAreaDate
                 TwoStream_SEBLeafAreaDate.i
                 "seb_stomatal_resistance must be jarvis or ball_berry, not 'medlyn'"
                 "erf.radiation.seb_stomatal_resistance=medlyn")
  add_test_abort(TwoStream_SEBStomatalResistanceAbortNeedsVegetation
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_stomatal_resistance is used only with erf.radiation.seb_vegetation_type"
                 "erf.radiation.seb_stomatal_resistance=ball_berry")

  # The start-up checks of erf.radiation.seb_soil_under_canopy and seb_stem_area_index.
  set(_leaf_deck ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBLeafAreaDate)
  set(_fixed_lai "erf.radiation.seb_leaf_area_index_follows_date=false erf.radiation.seb_leaf_area_index=2.0")
  add_test_abort(TwoStream_SEBSoilUnderCanopyAbortNeedsVegetation
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_under_canopy = true needs erf.radiation.seb_vegetation_type"
                 "erf.radiation.seb_soil_under_canopy=true")
  add_test_abort(TwoStream_SEBSoilUnderCanopyAbortStemUnused
                 ${_leaf_deck} TwoStream_SEBLeafAreaDate.i
                 "seb_stem_area_index is used only with erf.radiation.seb_soil_under_canopy"
                 "${_fixed_lai} erf.radiation.seb_stem_area_index=1.0")
  add_test_abort(TwoStream_SEBSoilUnderCanopyAbortStemNegative
                 ${_leaf_deck} TwoStream_SEBLeafAreaDate.i
                 "seb_stem_area_index must be >= 0"
                 "${_fixed_lai} erf.radiation.seb_soil_under_canopy=true erf.radiation.seb_stem_area_index=-0.5")
  add_test_abort(TwoStream_SEBSoilUnderCanopyAbortStemWithDate
                 ${_leaf_deck} TwoStream_SEBLeafAreaDate.i
                 "erf.radiation.seb_stem_area_index as well"
                 "erf.radiation.seb_soil_under_canopy=true erf.radiation.seb_stem_area_index=1.0")
  add_test_abort(TwoStream_SEBSoilUnderCanopyAbortNeedsDate
                 ${_leaf_deck} TwoStream_SEBLeafAreaDate.i
                 "erf.radiation.seb_stem_area_index, or a valid start_datetime"
                 "${_fixed_lai} erf.radiation.seb_soil_under_canopy=true \"start_datetime=2026-13-01 00:00:00\"")

  # Each start-up check of erf.radiation.seb_canopy_interception stops the run with its own
  # message.
  set(_canopy_deck ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBCanopyWater)
  add_test_abort(TwoStream_SEBCanopyWaterAbortCapacityUnused
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_water_capacity_kg_m2 is used only with"
                 "erf.radiation.seb_canopy_interception=false erf.radiation.seb_canopy_water_capacity_kg_m2=0.2")
  add_test_abort(TwoStream_SEBCanopyWaterAbortInitialUnused
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_water_initial_kg_m2 is used only with"
                 "erf.radiation.seb_canopy_interception=false erf.radiation.seb_canopy_water_initial_kg_m2=0.1")
  add_test_abort(TwoStream_SEBCanopyWaterAbortNeedsVegetation
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_interception = true needs erf.radiation.seb_vegetation_type"
                 "erf.radiation.seb_vegetation_type=0")
  add_test_abort(TwoStream_SEBCanopyWaterAbortNeedsPrecipitation
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_interception = true needs erf.radiation.seb_precipitation_source"
                 "erf.radiation.seb_precipitation_source=none erf.radiation.seb_deep_prognostic_enable=false")
  add_test_abort(TwoStream_SEBCanopyWaterAbortWithSnow
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "cannot be used with erf.radiation.seb_snow_enable"
                 "erf.radiation.seb_snow_enable=true")
  add_test_abort(TwoStream_SEBCanopyWaterAbortWithSoilUnderCanopy
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "cannot be used with erf.radiation.seb_soil_under_canopy"
                 "erf.radiation.seb_soil_under_canopy=true erf.radiation.seb_stem_area_index=1.0")
  add_test_abort(TwoStream_SEBCanopyWaterAbortCapacityZero
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_water_capacity_kg_m2 must be in .0, 2.; got"
                 "erf.radiation.seb_canopy_water_capacity_kg_m2=0.0")
  add_test_abort(TwoStream_SEBCanopyWaterAbortCapacityLarge
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_water_capacity_kg_m2 must be in .0, 2.; got"
                 "erf.radiation.seb_canopy_water_capacity_kg_m2=2.5")
  add_test_abort(TwoStream_SEBCanopyWaterAbortCapacityJustAbove
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_water_capacity_kg_m2 must be in .0, 2.; got"
                 "erf.radiation.seb_canopy_water_capacity_kg_m2=2.0001")
  add_test_abort(TwoStream_SEBCanopyWaterAbortInitialNotFinite
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_water_initial_kg_m2 must be >= 0; got"
                 "erf.radiation.seb_canopy_water_initial_kg_m2=inf")
  add_test_abort(TwoStream_SEBCanopyWaterAbortInitialNegative
                 ${_canopy_deck} TwoStream_SEBCanopyWater.i
                 "seb_canopy_water_initial_kg_m2 must be >= 0"
                 "erf.radiation.seb_canopy_water_initial_kg_m2=-0.1")

  # Each start-up check of the force-restore hydrology stops the run with its own message:
  # one step of the deck above per check, with the inputs that reach it.
  add_test_abort(TwoStream_SEBHydrologyAbortPrecipSourceValue
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_precipitation_source must be none or microphysics"
                 "erf.radiation.seb_precipitation_source=rain")
  add_test_abort(TwoStream_SEBHydrologyAbortNeedsPrognostic
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "need erf.radiation.seb_prognostic_enable = true"
                 "erf.radiation.seb_prognostic_enable=false erf.radiation.seb_deep_prognostic_enable=true")
  add_test_abort(TwoStream_SEBHydrologyAbortDrainageNeedsDeep
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_drainage_enable needs erf.radiation.seb_deep_prognostic_enable"
                 "erf.radiation.seb_drainage_enable=true")
  add_test_abort(TwoStream_SEBHydrologyAbortDeepDepthUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_deep_layer_depth_m is used only with"
                 "erf.radiation.seb_deep_layer_depth_m=2")
  add_test_abort(TwoStream_SEBHydrologyAbortC3Unused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_drainage_c3_m is used only with"
                 "erf.radiation.seb_drainage_c3_m=0.2")
  add_test_abort(TwoStream_SEBHydrologyAbortPorosityUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_porosity is used only with"
                 "erf.radiation.seb_soil_porosity=0.4")
  add_test_abort(TwoStream_SEBHydrologyAbortFcUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_moisture_fc is used only with"
                 "erf.radiation.seb_soil_moisture_fc=0.3")
  add_test_abort(TwoStream_SEBHydrologyAbortWiltUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_moisture_wilt is used only with"
                 "erf.radiation.seb_soil_moisture_wilt=0.1")
  add_test_abort(TwoStream_SEBHydrologyAbortFcRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_moisture_fc must be in"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_drainage_enable=true erf.radiation.seb_drainage_c3_m=0.2 erf.radiation.seb_soil_porosity=0.4 erf.radiation.seb_soil_moisture_fc=1.5")
  add_test_abort(TwoStream_SEBHydrologyAbortDeepDepthShallow
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_deep_layer_depth_m must be deeper than"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.4 erf.radiation.seb_deep_layer_depth_m=0.05")
  add_test_abort(TwoStream_SEBHydrologyAbortDrainageNeedsFc
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "needs a field capacity"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_drainage_enable=true erf.radiation.seb_drainage_c3_m=0.2 erf.radiation.seb_soil_porosity=0.4")
  add_test_abort(TwoStream_SEBHydrologyAbortC3Positive
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_drainage_c3_m must be given and > 0"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_drainage_enable=true erf.radiation.seb_soil_moisture_fc=0.3 erf.radiation.seb_soil_porosity=0.4")
  add_test_abort(TwoStream_SEBHydrologyAbortSoilTypeAndPorosity
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "do not also give erf.radiation.seb_soil_porosity"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_type=3 erf.radiation.seb_soil_porosity=0.4")
  add_test_abort(TwoStream_SEBHydrologyAbortNeedsPorosity
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "need a porosity"
                 "erf.radiation.seb_deep_prognostic_enable=true")
  add_test_abort(TwoStream_SEBHydrologyAbortPorosityRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_porosity must be in"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=1.5")
  add_test_abort(TwoStream_SEBHydrologyAbortFcBelowPorosity
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "must be below erf.radiation.seb_soil_porosity"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_drainage_enable=true erf.radiation.seb_drainage_c3_m=0.2 erf.radiation.seb_soil_moisture_fc=0.45 erf.radiation.seb_soil_porosity=0.4")
  add_test_abort(TwoStream_SEBHydrologyAbortDefaultAbovePorosity
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "must not exceed"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.005")
  add_test_abort(TwoStream_SEBHydrologyAbortMicrophysicsScheme
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "needs a microphysics scheme that accumulates"
                 "erf.radiation.seb_precipitation_source=microphysics erf.radiation.seb_soil_porosity=0.4 erf.moisture_model=SatAdj")
  add_test_abort(TwoStream_SEBHydrologyAbortLandSurfaceModel
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "turn them off with a land-surface model"
                 "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.4 erf.land_surface_model=SLM slm.nsoil=2 \"slm.soil_dz=0.1 0.4\" slm.sw0=0.6 slm.st0=300 slm.clay0=13 slm.sand0=17")
  add_test_abort(TwoStream_SEBHydrologyAbortQMaxBelowPorosity
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "must be at or above erf.radiation.seb_soil_porosity"
                 "erf.radiation.seb_precipitation_source=microphysics erf.radiation.seb_soil_porosity=0.4 erf.radiation.seb_prognostic_q_max=0.3")

  # Each start-up check of the force-restore soil ice stops the run with its own message:
  # one step per check, with the inputs that reach it. The checks of an input given without
  # the soil ice use the deck without it; the others the soil-ice deck.
  add_test_abort(TwoStream_SEBSoilIceAbortSfcDefaultUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_ice_sfc_default is used only with"
                 "erf.radiation.seb_soil_ice_sfc_default=0.05")
  add_test_abort(TwoStream_SEBSoilIceAbortDeepDefaultUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_soil_ice_deep_default is used only with"
                 "erf.radiation.seb_soil_ice_deep_default=0.05")
  add_test_abort(TwoStream_SEBSoilIceAbortNeedsDeepReservoir
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_soil_freezing_enable needs erf.radiation.seb_deep_prognostic_enable"
                 "erf.radiation.seb_deep_prognostic_enable=false")
  add_test_abort(TwoStream_SEBSoilIceAbortSoilTypeMap
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_soil_freezing_enable = true cannot be used with erf.radiation.seb_soil_type_from_file"
                 "erf.radiation.seb_soil_type_from_file=true erf.radiation.seb_soil_type=3 erf.radiation.seb_surface_layer_uses_moisture=true")
  add_test_abort(TwoStream_SEBSoilIceAbortPorosity
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "must be above 0.01 with erf.radiation.seb_soil_freezing_enable"
                 "erf.radiation.seb_soil_porosity=0.01 erf.radiation.seb_q_sfc_default=0.005 erf.radiation.seb_q_deep_default=0.005")
  add_test_abort(TwoStream_SEBSoilIceAbortTMin
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_prognostic_t_min_k .274.000000. must be at or below 273.16"
                 "erf.radiation.seb_prognostic_t_min_k=274.0 erf.rad_t_sfc=280.0 erf.radiation.seb_t_deep_default=280.0")
  add_test_abort(TwoStream_SEBSoilIceAbortTMax
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_prognostic_t_max_k .273.000000. must be at or above 273.16"
                 "erf.radiation.seb_prognostic_t_max_k=273.0")
  add_test_abort(TwoStream_SEBSoilIceAbortSfcDefaultNegative
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_soil_ice_sfc_default must be in .0, 0.440000."
                 "erf.radiation.seb_soil_ice_sfc_default=-0.01")
  add_test_abort(TwoStream_SEBSoilIceAbortSfcDefaultRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_soil_ice_sfc_default must be in .0, 0.440000."
                 "erf.radiation.seb_soil_ice_sfc_default=0.445 erf.radiation.seb_q_sfc_default=0.0")
  add_test_abort(TwoStream_SEBSoilIceAbortDeepDefaultNegative
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_soil_ice_deep_default must be in .0, 0.440000."
                 "erf.radiation.seb_soil_ice_deep_default=-0.01")
  add_test_abort(TwoStream_SEBSoilIceAbortDeepDefaultRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_soil_ice_deep_default must be in .0, 0.440000."
                 "erf.radiation.seb_soil_ice_deep_default=0.445 erf.radiation.seb_q_deep_default=0.0")
  add_test_abort(TwoStream_SEBSoilIceAbortSfcPoresFull
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "plus seb_q_sfc_default .0.300000. must not exceed"
                 "erf.radiation.seb_soil_ice_sfc_default=0.2")
  add_test_abort(TwoStream_SEBSoilIceAbortDeepPoresFull
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "plus seb_q_deep_default .0.300000. must not exceed"
                 "erf.radiation.seb_soil_ice_deep_default=0.2")
  add_test_abort(TwoStream_SEBSoilIceAbortQMin
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_prognostic_q_min .0.050000. must be at or below 0.01"
                 "erf.radiation.seb_prognostic_q_min=0.05")
  add_test_abort(TwoStream_SEBSoilIceAbortQMax
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSoilIce
                 TwoStream_SEBSoilIce.i
                 "seb_prognostic_q_max .0.400000. must be at or above"
                 "erf.radiation.seb_prognostic_q_max=0.40 erf.radiation.seb_precipitation_source=none")
  # Each start-up check of the force-restore snow layer stops the run with its own message:
  # one step per check, with the inputs that reach it. The checks of an input that is absent
  # from a deck (the first three, and the prognostic balance and the precipitation source
  # with their own porosity check ahead) use the deck without the snow layer; the others the
  # snow deck.
  add_test_abort(TwoStream_SEBSnowAbortInitialSweUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_initial_swe_kg_m2 is used only with"
                 "erf.radiation.seb_snow_initial_swe_kg_m2=5.0")
  add_test_abort(TwoStream_SEBSnowAbortAlbedoUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_albedo is used only with"
                 "erf.radiation.seb_snow_albedo=0.8")
  add_test_abort(TwoStream_SEBSnowAbortCriticalSweUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_critical_swe_kg_m2 is used only with"
                 "erf.radiation.seb_snow_critical_swe_kg_m2=20.0")
  add_test_abort(TwoStream_SEBSnowAbortNeedsPrognostic
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_enable needs erf.radiation.seb_prognostic_enable"
                 "erf.radiation.seb_snow_enable=true erf.radiation.seb_prognostic_enable=false")
  add_test_abort(TwoStream_SEBSnowAbortNeedsMicrophysicsSource
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_enable needs erf.radiation.seb_precipitation_source"
                 "erf.radiation.seb_snow_enable=true")
  # The snow's own vapor flux: given without the snow layer (even as false), and without
  # the surface moisture of the balance or a soil category in the surface layer.
  add_test_abort(TwoStream_SEBSnowAbortDirectSublimationUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_direct_sublimation is used only with"
                 "erf.radiation.seb_snow_direct_sublimation=false")
  add_test_abort(TwoStream_SEBSnowAbortDirectSublimationNeedsMoisture
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_direct_sublimation = true needs erf.radiation.seb_surface_layer_uses_moisture"
                 "erf.radiation.seb_snow_direct_sublimation=true")
  add_test_abort(TwoStream_SEBSnowAbortDirectSublimationNeedsSoilType
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_direct_sublimation = true needs erf.radiation.seb_soil_type"
                 "erf.radiation.seb_snow_direct_sublimation=true erf.radiation.seb_surface_layer_uses_skin=true erf.radiation.seb_surface_layer_uses_moisture=true")
  add_test_abort(TwoStream_SEBSnowAbortNeedsRadiationFluxes
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_enable needs erf.radiation.seb_use_radiation_fluxes"
                 "erf.radiation.seb_use_radiation_fluxes=false")
  add_test_abort(TwoStream_SEBSnowAbortDiffuseAlbedo
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "surface_albedo_sw_diffuse cannot be given with"
                 "erf.radiation.surface_albedo_sw_diffuse=0.2")
  # The snow density, albedo and heat capacity (erf.radiation.seb_snow_ageing_enable): given
  # without the snow layer, each of its inputs given without it, with the soil ice, and each
  # range check.
  add_test_abort(TwoStream_SEBSnowAbortAgeingUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_ageing_enable is used only with"
                 "erf.radiation.seb_snow_ageing_enable=true")
  foreach(ageing_input
          "DensityMin seb_snow_density_min_kg_m3 120.0"
          "DensityMax seb_snow_density_max_kg_m3 400.0"
          "InitialDensity seb_snow_initial_density_kg_m3 200.0"
          "AlbedoMin seb_snow_albedo_min 0.4"
          "AlbedoMax seb_snow_albedo_max 0.9"
          "AlbedoRefresh seb_snow_refresh_swe_kg_m2 5.0"
          "ThermalSwe seb_snow_thermal_swe_kg_m2 50.0")
    separate_arguments(ageing_input)
    list(GET ageing_input 0 ageing_tag)
    list(GET ageing_input 1 ageing_key)
    list(GET ageing_input 2 ageing_value)
    add_test_abort(TwoStream_SEBSnowAbortAgeing${ageing_tag}Unused
                   ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                   TwoStream_SEBSnow.i
                   "${ageing_key} is used only with erf.radiation.seb_snow_ageing_enable"
                   "erf.radiation.${ageing_key}=${ageing_value}")
    # The same input without the snow layer at all.
    add_test_abort(TwoStream_SEBSnowAbortAgeing${ageing_tag}NoSnow
                   ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                   TwoStream_SEBSurfaceLayerFluxes.i
                   "${ageing_key} is used only with"
                   "erf.radiation.${ageing_key}=${ageing_value}")
  endforeach()
  # The masking of the snow by the canopy (erf.radiation.seb_snow_canopy_masking): given
  # without the snow layer, without the ageing, without the deep reservoir, and without a
  # vegetation type.
  add_test_abort(TwoStream_SEBSnowAbortCanopyMaskingNoSnow
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_canopy_masking is used only with erf.radiation.seb_snow_enable"
                 "erf.radiation.seb_snow_canopy_masking=true")
  add_test_abort(TwoStream_SEBSnowAbortCanopyMaskingNoAgeing
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_canopy_masking is used only with erf.radiation.seb_snow_ageing_enable"
                 "erf.radiation.seb_snow_canopy_masking=false")
  add_test_abort(TwoStream_SEBSnowAbortCanopyMaskingNoDeepReservoir
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_canopy_masking = true needs erf.radiation.seb_deep_prognostic_enable = true"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_canopy_masking=true")
  add_test_abort(TwoStream_SEBSnowAbortCanopyMaskingNoVegetation
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_canopy_masking = true needs erf.radiation.seb_vegetation_type"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_snow_canopy_masking=true")
  add_test_abort(TwoStream_SEBSnowAbortAgeingDensityMinRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_density_min_kg_m3 must be finite and > 0"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_density_min_kg_m3=0.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingDensityMaxBelowMin
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_density_max_kg_m3 must be above"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_density_max_kg_m3=100.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingDensityMaxAboveIce
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_density_max_kg_m3 must be above .* and at most 900"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_density_max_kg_m3=950.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingInitialDensityRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_initial_density_kg_m3 must be in"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_initial_density_kg_m3=350.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingInitialDensityBelowMin
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_initial_density_kg_m3 must be in"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_initial_density_kg_m3=90.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingInitialDensityNoSnowAtStart
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_initial_density_kg_m3 is used only with erf.radiation.seb_snow_initial_swe_kg_m2 > 0"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_initial_density_kg_m3=200.0 erf.radiation.seb_snow_initial_swe_kg_m2=0.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingAlbedoMinRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_albedo_min must be in \\[0, 1\\)"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_albedo_min=-0.1")
  add_test_abort(TwoStream_SEBSnowAbortAgeingAlbedoMinAboveOne
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_albedo_min must be in \\[0, 1\\)"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_albedo_min=1.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingAlbedoMaxBelowMin
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_albedo_max must be in"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_albedo_max=0.5 erf.radiation.seb_snow_albedo=0.5")
  add_test_abort(TwoStream_SEBSnowAbortAgeingInitialAlbedoBelowMin
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_albedo, the snow albedo at the start"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_albedo=0.4")
  add_test_abort(TwoStream_SEBSnowAbortAgeingAlbedoMaxRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_albedo_max must be in"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_albedo_max=1.1")
  add_test_abort(TwoStream_SEBSnowAbortAgeingInitialAlbedoRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_albedo, the snow albedo at the start"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_albedo=0.9")
  add_test_abort(TwoStream_SEBSnowAbortAgeingAlbedoRefreshRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_refresh_swe_kg_m2 must be finite and > 0"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_refresh_swe_kg_m2=0.0")
  add_test_abort(TwoStream_SEBSnowAbortAgeingThermalSweRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_thermal_swe_kg_m2 must be finite and > 0"
                 "erf.radiation.seb_snow_ageing_enable=true erf.radiation.seb_snow_thermal_swe_kg_m2=-1.0")
  # The snow roughness (erf.radiation.seb_snow_roughness): given without the snow layer, its
  # length given without it or out of range, and a surface layer whose land roughness the
  # snow cannot blend onto (a flux type without a roughness length, a roughness file).
  add_test_abort(TwoStream_SEBSnowAbortRoughnessUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSurfaceLayerFluxes
                 TwoStream_SEBSurfaceLayerFluxes.i
                 "seb_snow_roughness is used only with"
                 "erf.radiation.seb_snow_roughness=true")
  add_test_abort(TwoStream_SEBSnowAbortRoughnessLengthUnused
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_roughness_length_m is used only with"
                 "erf.radiation.seb_snow_roughness_length_m=0.002")
  add_test_abort(TwoStream_SEBSnowAbortRoughnessLengthRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_roughness_length_m must be finite and > 0"
                 "erf.radiation.seb_snow_roughness=true erf.radiation.seb_snow_roughness_length_m=0.0")
  add_test_abort(TwoStream_SEBSnowAbortRoughnessLengthAboveZref
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_roughness_length_m .* must be below erf.most.zref"
                 "erf.radiation.seb_snow_roughness=true erf.radiation.seb_snow_roughness_length_m=30.0")
  add_test_abort(TwoStream_SEBSnowAbortRoughnessFluxType
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_roughness = true cannot be used: the surface layer.s flux type is not moeng"
                 "erf.radiation.seb_snow_roughness=true erf.surface_layer.flux_type=bulk_coeff erf.most.Cd=0.001 erf.most.Ch=0.001 erf.most.Cq=0.001")
  add_test_abort(TwoStream_SEBSnowAbortRoughnessFile
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "most.roughness_file_name gives each column its roughness"
                 "erf.radiation.seb_snow_roughness=true erf.most.roughness_file_name=snow_roughness.txt")
  add_test_abort(TwoStream_SEBSnowAbortTMinAboveMelt
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "must be at or below 273.16"
                 "erf.radiation.seb_prognostic_t_min_k=280.0")
  add_test_abort(TwoStream_SEBSnowAbortInitialSweRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_initial_swe_kg_m2 must be finite and >= 0"
                 "erf.radiation.seb_snow_initial_swe_kg_m2=-1.0")
  add_test_abort(TwoStream_SEBSnowAbortAlbedoRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_albedo must be in"
                 "erf.radiation.seb_snow_albedo=1.5")
  add_test_abort(TwoStream_SEBSnowAbortCriticalSweRange
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_SEBSnow
                 TwoStream_SEBSnow.i
                 "seb_snow_critical_swe_kg_m2 must be finite and > 0"
                 "erf.radiation.seb_snow_critical_swe_kg_m2=0.0")
endif()
add_test_plotfile_header(Plotfile3D_TwoStreamHeatingSelection "" "erf_exec" "plt00000")

# The two-stream radiation tests stay registered but do not run: DISABLED keeps
# them listed by ctest (reported as "Not Run (Disabled)") without executing them.
# Remove this block to re-enable them. TwoStream_SEBSoilMoisture is not on the list:
# its twelve legs of 1 to 20 steps on a 4 x 4 x 16 grid take about a minute in Debug.
foreach(_two_stream_test IN ITEMS
    TwoStream_ColumnHeating
    TwoStream_ColumnHeating_Terrain
    TwoStream_ColumnHeating_TwoLevel
    TwoStream_NoahMPLevels
    TwoStream_NestedPatch
    TwoStream_PrognosticSEBMultiLevel
    TwoStream_PrognosticSEBShallowNest
    TwoStream_PrognosticSEBShallowNestSurfaceLayer
    TwoStream_PrognosticSEBLateLevel
    TwoStream_PrognosticSEBRegrid
    TwoStream_PrognosticSEB_Restart
    TwoStream_PrognosticSEB_RegridOnRestart
    TwoStream_SEBSurfaceLayerFluxes
    TwoStream_SEBSurfaceLayerFluxesMultiLevel
    TwoStream_SEBDefaultReplacedWarning
    Plotfile3D_TwoStreamHeatingSelection)
  if(TEST ${_two_stream_test})
    set_tests_properties(${_two_stream_test} PROPERTIES DISABLED TRUE)
  endif()
endforeach()

add_test_0(CouetteFlow_x                     "" "erf_exec" "plt00050")
add_test_0(CouetteFlow_y                     "" "erf_exec" "plt00050")

# Couette spin-up with a fine patch over the lower half of the column: the vertical implicit
# solve closes each fine column at the coarse/fine boundary with the coarse data at the stage time.
#
# Both tests are compared with looser tolerances than the default.  Between compilers the answers
# differ by ~1e-9 relative (x_velocity), and z_velocity, which is zero but for roundoff, by ~3e-8
# absolute (Apple Clang against GNU); a lagged closure moves them by ~1e-2 (CouetteFlow) and
# ~4e-3 relative in qv (MoistDiffusion), so these tolerances still catch it.
add_test_r(CouetteFlow_ImplicitCF            "" "erf_exec" "plt00050"
           FCOMPARE_RTOL "1.0e-8" FCOMPARE_ATOL "1.0e-7")

# The same closure for the implicit moisture solve in slow_rhs_post (ERF_ImplicitPost.H): a
# moist layer diffusing down through a fine patch over the lower half of the column
set(_moist_cf_rtol "1.0e-8")
if(ERF_PRECISION STREQUAL "SINGLE")
    # Unchanged upstream accumulates ~6.6e-6 relative density roundoff over 200 steps.
    # At this deck's qv <= 0.01, the unchanged 1e-7 absolute bound still controls
    # moisture accuracy and rejects the >8e-7 absolute error of a lagged closure.
    set(_moist_cf_rtol "1.0e-5")
endif()
add_test_r(MoistDiffusion_ImplicitCF         "" "erf_exec" "plt00200"
           FCOMPARE_RTOL "${_moist_cf_rtol}" FCOMPARE_ATOL "1.0e-7")
unset(_moist_cf_rtol)

# CouetteFlow_ImplicitCF with the implicit solves after the last acoustic substep of each stage
# (erf.implicit_before_substep = false).  Until erf-model/ERF#4333 was fixed the new state's ghost
# cells were not filled before those solves, and the momentum solve divided by a zero wall density
add_test_r(CouetteFlow_ImplicitCF_PostSubstep "" "erf_exec" "plt00050"
           FCOMPARE_RTOL "1.0e-8" FCOMPARE_ATOL "1.0e-7")

# A level whose PBL scheme does its own column solve (native SHOC; MYNN-EDMF with tendency
# coupling) under a Deardorff LES patch over the lower half of the column (erf-model/ERF#5589).
# Only the fine level solves its vertical diffusion implicitly: its columns are closed at the
# coarse/fine boundary with data from a level that solves nothing implicitly, and the implicit
# vertical fluxes of (rho theta), KE and moisture are refluxed through the top of the patch.
add_test_r(SHOC_LES_ImplicitCF               "" "erf_exec" "plt00020")
add_test_r(MYNNEDMF_LES_ImplicitCF           "" "erf_exec" "plt00020")

# Four levels (2 2 1 refinement), each refined level stopping below the domain top, two-way
# coupling, uniform flow.  AmrMesh::MakeNewGrids builds the levels one at a time and then
# regenerates them all from level 0 once the finest level exists; levels 1 and 2 grow by the
# proper-nesting buffer in that pass and are made from scratch a second time, level 3 is not.
# Level 2 must then rebuild the flux register on its interface with level 3, which was built from
# its first grids, and fill its own ghost cells, which the second tagging pass otherwise fills from
# a level 1 whose ghost cells are still empty (erf-model/ERF#4988).  The test requires the log to
# show that second pass (level 2 made from scratch twice, level 3 once), so that a change in grid
# generation cannot make it vacuous, and the uniform flow to stay uniform on every level over three
# steps (plt00000 against plt00003).  Without the register the first step faults or stops on the
# assertion in getAdvFluxReg; without the ghost fill the initial state is up to 3.7 m/s off and the
# multigrid pressure solve fails in the second step.  The log is printed when a check fails.
function(add_test_twoway_scratch_regrid TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(FCOMPARE_FLAGS "--abort_if_not_all_found -r 1.0e-12 --abs_tol 1.0e-10")
    set(test_command sh -c "( ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i amrex.call_addr2line=0 > ${test_log} 2>&1 && grep -q 'Coarse STEP 3 ends' ${test_log} && test $(grep -c 'BA FROM SCRATCH AT LEVEL 2' ${test_log}) -eq 2 && test $(grep -c 'BA FROM SCRATCH AT LEVEL 3' ${test_log}) -eq 1 && ${MPI_FCOMP_COMMANDS} ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${CURRENT_TEST_BINARY_DIR}/plt00000 ${CURRENT_TEST_BINARY_DIR}/plt00003 ) || ( cat ${test_log} && false )")
    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${test_log}"
    )
endfunction(add_test_twoway_scratch_regrid)
add_test_twoway_scratch_regrid(TwoWay_FourLevels_PartialDepth)

# Anelastic projection by multigrid (erf.use_fft = 0) on a constant-dz mesh whose cells are 4 times
# longer in x (2-D, y hidden), or in x and y (3-D), than in z.  With every direction coarsened
# together the V-cycle diverged at this aspect ratio and the run stopped in the first step
# (erf-model/ERF#5064); the anisotropic directions are now coarsened on their own.  The test
# requires the log to show the multigrid solves (so that a switch to another solver cannot make it
# vacuous) and the run to finish two steps.
function(add_test_mlmg_aniso TEST_NAME OPTIONS)
    set(TEST_FILES_DIR "DensityCurrent_anelastic")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(test_command sh -c "( ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/DensityCurrent_anelastic.i erf.use_fft=0 erf.mg_v=1 max_step=2 erf.plot_int_1=-1 ${OPTIONS} amrex.call_addr2line=0 > ${test_log} 2>&1 && grep -q 'MLMG: Final Iter' ${test_log} && grep -q 'Coarse STEP 2 ends' ${test_log} ) || ( cat ${test_log} && false )")
    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${test_log}"
    )
endfunction(add_test_mlmg_aniso)
add_test_mlmg_aniso(MLMG_Aniso_2D "amr.n_cell='64 1 64'")
add_test_mlmg_aniso(MLMG_Aniso_3D "amr.n_cell='64 16 64' geometry.prob_hi='25600 6400 6400'")

# Two-way coupling refluxes the diffusive as well as the advective fluxes, so in a closed domain the
# composite integral of a scalar is conserved across coarse/fine faces whatever transports it.
# Moisture diffuses through a face normal to z, with the vertical diffusion implicit (the deck as
# it stands, on a flat, a stretched and a terrain-fitted mesh) and explicit.  A scalar diffuses
# through faces normal to x, y and z: on a flat, a terrain-fitted (flat terrain and a hill) and a
# stretched mesh, with map factors, with 2 x 2 x 1 refinement, with the anelastic MidPoint and RK2
# integrators, and advected by a sheared flow with Smagorinsky diffusion alone.  The RK2 integrator
# applies the fluxes of both of its stages, so it is also run with the scalar advected and not
# diffused
set(_moist_cons_options "max_step=100 erf.plot_int_1=-1")
add_test_conservation(Conservation_MoistDiffusion_Implicit MoistDiffusion_ImplicitCF "RHO QTOTAL"
    OPTIONS "${_moist_cons_options}")
add_test_conservation(Conservation_MoistDiffusion_ImplicitStretched MoistDiffusion_ImplicitCF "RHO QTOTAL"
    OPTIONS "${_moist_cons_options} erf.initial_dz=0.4")
add_test_conservation(Conservation_MoistDiffusion_ImplicitTerrain MoistDiffusion_ImplicitCF "RHO QTOTAL"
    OPTIONS "${_moist_cons_options} erf.terrain_type=StaticFittedMesh")
add_test_conservation(Conservation_MoistDiffusion_Explicit MoistDiffusion_ImplicitCF "RHO QTOTAL"
    OPTIONS "${_moist_cons_options} erf.alpha_C=0.4 erf.vert_implicit=false")
add_test_conservation(Conservation_ScalarDiffusion_Flat      ScalarDiffusion_Reflux "RHO SCALAR")
# A closed, fully compressible box over terrain that slopes into its slip walls, with a warm
# bubble setting up the flow: the acoustic substeps must keep the normal momentum on the wall
# faces at zero, or mass crosses the walls (3e-11 to 1e-10 relative in 40 steps before the fix,
# roundoff after it).
# A ridge sloping into the x walls, one sloping into the y walls, and a radial hill.
# Double precision only: the leak is 3e-11 to 1e-10 relative, far below the 5 digits the
# conservation check asks of a single-precision run, which would pass without the fix
if(ERF_PRECISION STREQUAL "DOUBLE")
    add_test_conservation(Conservation_TerrainSlipWall_RidgeX TerrainSlipWall_Mass "MASS")
    add_test_conservation(Conservation_TerrainSlipWall_RidgeY TerrainSlipWall_Mass "MASS"
        OPTIONS "prob.dir=1 prob.bubble_x_c=500.0 prob.bubble_y_c=400.0")
    add_test_conservation(Conservation_TerrainSlipWall_Hill   TerrainSlipWall_Mass "MASS"
        OPTIONS "prob.dir=2")
    # The same box without terrain, as the substep without terrain sees it (the terrain inputs
    # of the deck are then not read).  With theta given on the four side walls (290 K against
    # about 300 K inside) the ghost cells of (rho theta) are not an even reflection and the
    # pressure gradient on the wall faces is not zero; with fast Rayleigh damping toward a
    # 5 / 3 m/s wind the damping is not zero on the wall faces.  Before that substep held the
    # wall faces at their stage value, the mass changed by 2.7e-8 and 4.1e-6 relative in 40 steps
    add_test_conservation(Conservation_SlipWallTheta_Flat     TerrainSlipWall_Mass "MASS"
        OPTIONS "erf.terrain_type=None prob.custom_terrain_type=None xlo.theta=290.0 xhi.theta=290.0 ylo.theta=290.0 yhi.theta=290.0")
    add_test_conservation(Conservation_SlipWallRayleigh_Flat  TerrainSlipWall_Mass "MASS"
        OPTIONS "erf.terrain_type=None prob.custom_terrain_type=None erf.input_sounding_file=input_sounding_wind erf.rayleigh_damping_type=FastExplicit erf.rayleigh_damp_U=1 erf.rayleigh_damp_V=1 erf.rayleigh_dampcoef=0.2 erf.rayleigh_zdamp=500.0")
endif()
# Pseudo-incompressible levels evolve rho and (rho theta), which are refluxed and averaged down:
# both must be conserved over two levels coupled two-way (a stratified flow over a hill)
add_test_conservation(Conservation_PseudoIncompressible_Mass     PseudoIncompressible_StratifiedHill "MASS")
add_test_conservation(Conservation_PseudoIncompressible_RhoTheta PseudoIncompressible_StratifiedHill "RHO THETA")
# A single pseudo-incompressible level keeps rho theta = rho0 theta0 to the tolerance of the solve
# (about 1e-10 here) with upwind dycore schemes: the projection and the advection of (rho theta)
# use the same upwind direction on each face (fixed by the projection) and the same ghost cells
if(ERF_PRECISION STREQUAL "DOUBLE")
  foreach(_sch Upwind_3rd Upwind_5th Centered_4th)
    add_test_pi_drift(PseudoIncompressible_Drift_${_sch} PseudoIncompressible_StratifiedHill -8
        OPTIONS "amr.max_level=0 erf.dycore_horiz_adv_type=${_sch} erf.dycore_vert_adv_type=${_sch}")
  endforeach()
  # With theta diffusion, the source term of the constraint (the lagged non-advective tendency of
  # rho theta plus the drift correction) keeps the drift at a few 1e-6 (about 1e-3 without it)
  add_test_pi_drift(PseudoIncompressible_Drift_Diffusion PseudoIncompressible_StratifiedHill -5
      OPTIONS "amr.max_level=0 erf.molec_diff_type=ConstantAlpha erf.alpha_T=10.0 erf.dynamic_viscosity=0.0")
  # A pseudo-incompressible inflow face with a given theta: rho theta enters as rho0 theta0 u, on
  # an Inflow face, an inflow_outflow face and with the theta from a dirichlet_file (#5265)
  add_test_pi_drift(PseudoIncompressible_Inflow PseudoIncompressibleInflowStratified -8)
  add_test_pi_drift(PseudoIncompressible_InflowOutflow PseudoIncompressibleInflowStratified -8
      OPTIONS "xlo.type=inflow_outflow")
  add_test_pi_drift(PseudoIncompressible_InflowOutflow_ThetaFile PseudoIncompressibleInflowStratified -8
      OPTIONS "xlo.type=inflow_outflow xlo.dirichlet_file=inflow_file")
endif()
add_test_conservation(Conservation_ScalarDiffusion_Terrain   ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.terrain_type=StaticFittedMesh")
add_test_conservation(Conservation_ScalarDiffusion_Hill      ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.terrain_type=StaticFittedMesh prob.custom_terrain_type=WoA prob.dir=2 prob.hmax=0.25 prob.L=0.15")
add_test_conservation(Conservation_ScalarDiffusion_Stretched ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.initial_dz=0.025")
add_test_conservation(Conservation_ScalarDiffusion_MapFactor ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.test_mapfactor=true")
# Compressible levels coupled two-way with map factors that vary in x and y average the face
# momenta down as mass fluxes, (rho u) ax/m_y, (rho v) ay/m_x and (rho w)/(m_x m_y) (#5359): a
# flow advecting the scalar through the faces of the fine patch, on a flat mesh and over a hill
set(_adv_mapfac_options "erf.test_mapfactor_amp=0.1 erf.molec_diff_type=None prob.U_0=10 prob.V_0=5")
foreach(_q MASS "RHO SCALAR")
  string(REPLACE " " "" _qn "${_q}")
  add_test_conservation(Conservation_${_qn}_Advection_VaryingMapFactor ScalarDiffusion_Reflux "${_q}"
      OPTIONS "${_adv_mapfac_options}")
  add_test_conservation(Conservation_${_qn}_Advection_Hill_VaryingMapFactor ScalarDiffusion_Reflux "${_q}"
      OPTIONS "${_adv_mapfac_options} erf.terrain_type=StaticFittedMesh prob.custom_terrain_type=WoA prob.dir=2 prob.hmax=0.25 prob.L=0.15")
endforeach()
add_test_conservation(Conservation_ScalarDiffusion_Ratio221  ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "'amr.ref_ratio_vect=2 2 1'")
add_test_conservation(Conservation_ScalarDiffusion_Anelastic ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.compressibility_type=Anelastic erf.timestepping_type=MidPoint")
# Three levels, the third inside the second: the flux register of the level 1/2 interface is reset
# at the start of each level 1 step, so the pair must be synchronized at the end of each level 1
# step (ERF::synchronize_with_finer), not once at the end of the level 0 step.  Synchronized once
# per level 0 step, the composite (rho scalar) changes by 2e-7 relative.  The anelastic case halves
# the step: with subcycling, D dt / dx^2 is 0.2 on level 2, above the MidPoint (RK2) limit of 1/6.
set(_three_lev_options "amr.max_level=2 'amr.ref_ratio_vect=2 2 2 2 2 2' 'erf.refinement_indicators=box1 box2' erf.box2.max_level=2 'erf.box2.in_box_lo=0.375 0.375 0.0' 'erf.box2.in_box_hi=0.625 0.625 0.25'")
add_test_conservation(Conservation_ScalarDiffusion_ThreeLevels ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "${_three_lev_options}")
add_test_conservation(Conservation_ScalarDiffusion_ThreeLevels_Anelastic ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "${_three_lev_options} erf.compressibility_type=Anelastic erf.timestepping_type=MidPoint erf.fixed_dt=2.5e-5")
add_test_conservation(Conservation_ScalarDiffusion_AnelasticRK2 ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.compressibility_type=Anelastic erf.timestepping_type=RK2")
add_test_conservation(Conservation_ScalarAdvection_AnelasticRK2 ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.compressibility_type=Anelastic erf.timestepping_type=RK2 erf.molec_diff_type=None prob.U_0=10 prob.V_0=5")
add_test_conservation(Conservation_ScalarDiffusion_Smagorinsky ScalarDiffusion_Reflux "RHO SCALAR"
    OPTIONS "erf.molec_diff_type=None erf.les_type=Smagorinsky erf.Cs=0.2 prob.prob_type=12 prob.rad_0=0.25 prob.uRef=10 prob.zRef=1 prob.z0=0.01")

# On anelastic levels two-way coupling also refluxes (rho theta), advective and diffusive fluxes
# alike, so the composite integral of rho theta is conserved too (compressible levels do not reflux
# it).  theta is perturbed with the scalar's profile and diffused (alpha_T) through the faces of the
# fine patch: on a flat, a stretched and a terrain-fitted (hill, 2 x 2 x 1 refinement as anelastic
# terrain requires) mesh, with the MidPoint and RK2 integrators, and advected and not diffused
set(_theta_cons_options "erf.compressibility_type=Anelastic prob.theta_pert_amp=10 erf.alpha_T=1.0")
add_test_conservation(Conservation_ThetaDiffusion_Anelastic ScalarDiffusion_Reflux "RHO THETA"
    OPTIONS "${_theta_cons_options} erf.timestepping_type=MidPoint")
add_test_conservation(Conservation_ThetaDiffusion_AnelasticRK2 ScalarDiffusion_Reflux "RHO THETA"
    OPTIONS "${_theta_cons_options} erf.timestepping_type=RK2")
add_test_conservation(Conservation_ThetaDiffusion_AnelasticStretched ScalarDiffusion_Reflux "RHO THETA"
    OPTIONS "${_theta_cons_options} erf.timestepping_type=RK2 erf.initial_dz=0.025")
add_test_conservation(Conservation_ThetaDiffusion_AnelasticHill ScalarDiffusion_Reflux "RHO THETA"
    OPTIONS "${_theta_cons_options} erf.timestepping_type=RK2 erf.terrain_type=StaticFittedMesh prob.custom_terrain_type=WoA prob.dir=2 prob.hmax=0.25 prob.L=0.15 'amr.ref_ratio_vect=2 2 1'")
add_test_conservation(Conservation_ThetaAdvection_AnelasticRK2 ScalarDiffusion_Reflux "RHO THETA"
    OPTIONS "${_theta_cons_options} erf.timestepping_type=RK2 erf.molec_diff_type=None prob.U_0=10 prob.V_0=5")

# Under two-way coupling with acoustic substepping the fine level takes the fluxes through its
# coarse/fine faces from the coarse level's substeps (erf.cf_flux_history), so in a closed domain
# the composite mass is conserved to round-off.  On a terrain-fitted mesh those fluxes carry the
# face areas in x and y and are Omega in z (erf_substep_T).  A uniform wind over a hill drives
# flow through every coarse/fine face of the deck's patch, which ends inside the domain in x, in y
# and in z.  With erf.cf_flux_history = false the mass changes by 5e-7 relative over the run; flat
# ground under a uniform wind would conserve it either way
add_test_conservation(Conservation_Mass_Hill ScalarDiffusion_Reflux "MASS"
    OPTIONS "erf.terrain_type=StaticFittedMesh prob.custom_terrain_type=WoA prob.dir=2 prob.hmax=0.25 prob.L=0.15 prob.U_0=10 prob.V_0=5")
# On a flat mesh under two-way coupling the fine level advances the momentum on its x- and y-
# coarse/fine faces itself, and rho and (rho theta) are refluxed (ERF_CFFineMomentum.cpp).  Three
# levels, the third inside the second, with a uniform wind and a theta perturbation that sends
# sound through every coarse/fine face: the composite (rho theta) is conserved to round-off, which
# takes each pair of levels synchronized at the end of each step of its coarse level
# (ERF::synchronize_with_finer).  Under one-way coupling it changes by 4e-8 relative.  (The
# composite mass of this deck does not change measurably even under one-way coupling.)
set(_cf_fine_mom_options "amr.max_level=2 'amr.ref_ratio_vect=2 2 2 2 2 2' 'erf.refinement_indicators=box1 box2' erf.box2.max_level=2 'erf.box2.in_box_lo=0.375 0.375 0.0' 'erf.box2.in_box_hi=0.625 0.625 0.25' erf.molec_diff_type=None prob.U_0=10 prob.V_0=5 prob.theta_pert_amp=10")
add_test_conservation(Conservation_RHOTHETA_ThreeLevels_FineOwnedCF ScalarDiffusion_Reflux "RHO THETA"
    OPTIONS "${_cf_fine_mom_options}")

# Vertically stretched mesh with periodic z (geometry.is_periodic = 1 1 1): scalar and theta
# diffusive fluxes across the z = 0 <-> Lz seam must share the physical center-to-center spacing
# (dz[0] + dz[nz-1]) / 2 so F_z(0) == F_z(nz) and the domain integrals of rho*scalar and rho*theta
# are conserved to round-off under molecular + 3-D Smagorinsky diffusion.
add_test_conservation(Conservation_ScalarDiffusion_StretchedPeriodicZ StretchedPeriodicZ_Conservation "RHO SCALAR")
add_test_conservation(Conservation_ThetaDiffusion_StretchedPeriodicZ  StretchedPeriodicZ_Conservation "RHO THETA")
add_test_0(PoiseuilleFlow_x                  "" "erf_exec" "plt00010")
add_test_0(PoiseuilleFlow_y                  "" "erf_exec" "plt00010")
add_test_0(InitSoundingIdeal_stationary      "" "erf_exec" "plt00010")
add_test_0(Deardorff_stationary              "" "erf_exec" "plt00010")

# LSM tests are gated because they require large input files (wrfinput, etc)
# and can take several hours to run.
if(ERF_TEST_ENABLE_EXTRA_LSM_TESTS)
    # CASS case with external-driven radiation fluxes to SLM (no RRTMGP).
    # The listed plotfiles are compared only if the configured gold directory has them.
    add_test_lsm(SLM_CASS_SAMRadiation            "" "erf_exec"
                                                  LABELS "slm"
                                                  EXTRA_FILES "${PROJECT_SOURCE_DIR}/Tests/test_files/SLM_CASS_SAMRadiation/sounding_cass_interpolated"
                                                              "${PROJECT_SOURCE_DIR}/Tests/test_files/SLM_CASS_SAMRadiation/lsf_cass"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/CASS_32x32x156_50m_50m_1s_rad_coszrs_combined.nc"
                                                  PLTFILES "plt34500"
                                                           "plt_lsm_34500"
                                                           "plt_lsm_2D_34500")

    # LBA case using RRTMGP radiation
    add_test_lsm(SLM_LBA_RRTMGP                   "" "erf_exec"
                                                  LABELS "slm" "manual"
                                                  EXTRA_FILES "${PROJECT_SOURCE_DIR}/Tests/test_files/SLM_LBA_RRTMGP/snd_lba"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-gas-sw-g112.nc"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-gas-lw-g128.nc"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-cloud-optics-coeffs-sw.nc"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-cloud-optics-coeffs-lw.nc")

    # AWAKEN case testing the fully coupled real pathway
    add_test_lsm(SLM_AWAKEN                       "" "erf_exec"
                                                  LABELS "slm" "manual"
                                                  EXTRA_FILES "${ERF_TEST_EXTRA_FILES_DIRECTORY}/SLM_AWAKEN/wrfinput_d01"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/SLM_AWAKEN/wrfbdy_d01"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-gas-sw-g112.nc"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-gas-lw-g128.nc"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-cloud-optics-coeffs-sw.nc"
                                                              "${ERF_TEST_EXTRA_FILES_DIRECTORY}/rrtmgp-cloud-optics-coeffs-lw.nc")
endif()

if(ERF_ENABLE_PARTICLES)
    # These tests require machine-specific gold files due to platform-dependent initial sampling.
    # Without those gold files they can still be run to completion as smoke tests, which is the
    # only coverage they get on a machine that builds with assertions enabled.
    if(ERF_TEST_ENABLE_EXTRA_SDM_TESTS OR ERF_TEST_SDM_SMOKE_GATED)
        if(NOT ERF_TEST_ENABLE_EXTRA_SDM_TESTS)
            set(ERF_SDM_SMOKE_ONLY TRUE)
        endif()
        # log-normal distribution for radius
        add_test_sdm(SDM_RICO3D_InitSampling         ""  "erf_exec"   "plt00000" 1e-14 2e-13 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # mass-exponential distribution for mass
        add_test_sdm(SDM_Bubble2D_Adv_InitSampling   ""  "erf_exec"   "plt00000" 1e-14 1e-14 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # per-box high-multiplicity injection (stochastic cell scatter -> platform-specific gold)
        add_test_sdm(SDM_Bubble2D_PerBoxInjection    ""  "erf_exec"   "plt00050" 5e-12 5e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # passive advection of particles with injection (takes ~1200s on GitHub Windows CI)
        add_test_sdm(SDM_Bubble2D_Adv_wInjection     "" "erf_exec"  "plt00050" 5e-12 5e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # INAS sampled initialization for freezing temperature
        add_test_sdm(SDM_Bubble2D_Adv_TfzINAS        ""  "erf_exec"   "plt00000" 1e-14 1e-14 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # column case to test condensation
        add_test_sdm(SDM_SineMassFlux                "" "erf_exec" "plt00050" 1e-14 1e-14 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # recycling
        add_test_sdm(SDM_Box3D_Recycling             "" "erf_exec"  "plt00060" 5e-13 1e-14 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # INAS immersion freezing in a 1D cooling column (Tfz sampling -> platform-specific gold)
        add_test_sdm(SDM_FreezingShaft               "" "erf_exec"  "plt00001" 1e-12 1e-12 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
        # Collision processes: stochastic pair sampling and skipped on GPU (RNG/reduction ordering differs).
        if(NOT (ERF_ENABLE_CUDA OR ERF_ENABLE_HIP OR ERF_ENABLE_SYCL))
            # ice-ice aggregation (0D box)
            add_test_sdm(SDM_Box3D_IceAgg            "" "erf_exec"  "plt04500" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
            # warm-rain coalescence (0D box) -- one test per collection kernel.
            # These dominate the runtime and the kernels they cover already have
            # unit tests, so they are left out of the smoke pass.
            if(NOT ERF_SDM_SMOKE_ONLY)
                add_test_sdm(SDM_Box3D_Coal_Golovin      "" "erf_exec"  "plt04000" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
                add_test_sdm(SDM_Box3D_Coal_Halls        "" "erf_exec"  "plt04000" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
                add_test_sdm(SDM_Box3D_Coal_Longs        "" "erf_exec"  "plt04000" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
                add_test_sdm(SDM_Box3D_Coal_Sedimentation "" "erf_exec" "plt04000" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
            endif()
            # riming (ice collecting cloud droplets, 1D shaft)
            add_test_sdm(SDM_RimingShaft             "" "erf_exec"  "plt00400" 1e-12 1e-12 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
        endif()
        unset(ERF_SDM_SMOKE_ONLY)
    endif()

    # passive advection of particles
    add_test_sdm(SDM_Bubble2D_Adv                "" "erf_exec"  "plt00050" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # super-droplets on a terrain-fitted mesh: covers the pos(2) zeta convention
    add_test_sdm(SDM_Bubble2D_WoA                "" "erf_exec"  "plt00050" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # same case with MFIter tiling forced on: in-place kernels written over
    # grown tiles must still reproduce the untiled answer
    add_test_sdm(SDM_Bubble2D_Tiled              "" "erf_exec"  "plt00050" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false fabarray.mfiter_tile_size=8 8 8 ")
    add_test_sdm(SDM_Bubble2D_Adv_AMR1           "" "erf_exec"  "plt00050" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    add_test_sdm(SDM_Bubble2D_Adv_AMR2           "" "erf_exec"  "plt00025" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    add_test_sdm(SDM_Bubble3D_Adv                "" "erf_exec"  "plt00020" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    add_test_sdm(SDM_Bubble3D_Adv_AMR1           "" "erf_exec"  "plt00020" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    add_test_sdm(SDM_Bubble3D_Adv_AMR2           "" "erf_exec"  "plt00020" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # Gold files are MPI-rank-specific (particle-to-mesh FP ordering).
    if(ERF_ENABLE_MPI)
        add_test_sdm(SDM_MoistBubble2D_AMR1      "" "erf_exec"  "plt00020" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        #add_test_sdm(SDM_MoistBubble2D_AMR2      "" "erf_exec" "plt00020" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        add_test_sdm(SDM_MoistBubble3D_AMR1      "" "erf_exec"  "plt00020" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
        add_test_sdm(SDM_MoistBubble3D_AMR2      "" "erf_exec"  "plt00020" 1e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    endif()
    # fractional injection (sub-unity per-step multiplicity accumulates to one)
    add_test_sdm(SDM_Bubble2D_FracInjection      "" "erf_exec"  "plt00050" 5e-12 5e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # condensation/evaporation
    add_test_sdm(SDM_Box3D_Cond                  "" "erf_exec"  "plt00010" 2e-12 3e-13 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # ice freezing + deposition
    add_test_sdm(SDM_Box3D_IceFrzDep             "" "erf_exec"  "plt00010" 1e-14 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    if(NOT (ERF_ENABLE_HIP OR ERF_ENABLE_SYCL))
        # 1D sublimation shaft: monodisperse ice in a subsaturated column (supersedes the 0D box sublimation test)
        add_test_sdm(SDM_SublimationShaft            "" "erf_exec"  "plt00100" 1e-12 1e-12 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
    endif()
    # 1D melting layer: melting + mixed-phase fall as ice flakes descend into warmer air (supersedes the 0D box melting test)
    add_test_sdm(SDM_MeltingLayer                "" "erf_exec"  "plt00300" 1e-12 1e-12 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # terminal velocity
    add_test_sdm(SDM_Box3D_VTerm                 "" "erf_exec"  "plt00001" 5e-13 1e-14 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # Congestus case
    add_test_sdm(SDM_Congestus3D                 "" "erf_exec"  "plt00020" 5e-13 5e-13 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # RICO case
    add_test_sdm(SDM_RICO3D                      "" "erf_exec"  "plt00010" 5e-13 5e-13 INPUT_SOUNDING "input_sounding" RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # multispecies setup with dummy water species
    add_test_sdm(SDM_MultiSpecies_Bubble2D       "" "erf_exec"  "plt00001" 5e-12 1e-12 RUNTIME_OPTIONS "erf.vert_implicit=false ")
    # SDM decks whose particle data a Python script checks (statistical, no gold file);
    # CHECK_ARGS are the script and its arguments
    if(NOT WIN32 AND ERF_TEST_PYTHON)
        function(add_test_sdm_check TEST_NAME CHECK_ARGS)
            setup_test()
            resolve_test_exe("" "erf_exec" TEST_EXE)
            set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
            add_test(${TEST_NAME} sh -c
                "rm -rf plt0* && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${ERF_TEST_PYTHON} ${CHECK_ARGS}")
            set_tests_properties(${TEST_NAME} PROPERTIES
                TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
                LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
        endfunction(add_test_sdm_check)
        # Golovin coalescence on a stretched mesh: initial number density and decay rate of each
        # layer against the physical layer volumes
        add_test_sdm_check(SDM_StretchedCoalescence
                           "check_stretched_coalescence.py SDM_StretchedCoalescence.i plt00000 plt00300")
        # Sampled multiplicities with more than one varying component per super-droplet: weighted
        # moments of each component against its distribution
        add_test_sdm_check(SDM_Box3D_SampledMultiplicity
                           "check_sampled_multiplicity.py SDM_Box3D_SampledMultiplicity.i plt00000")
    endif()
endif()

#=============================================================================
# Canonical RANS cases (Exec/CanonicalTests/Canonical_RANS)
#
# Each case runs a short smoke deck and then its Python check script, which
# compares planar-averaged numbers against stated targets with tolerances.
# A clean exit alone is never the pass criterion.
#
# The decks run the anelastic projection with the FFT solver (erf.use_fft),
# which no CI configuration builds. The flat decks are therefore run here
# with the MLMG projection (erf.use_fft=false), and the terrain-fitted decks,
# whose general-terrain projection has no non-FFT path, are registered only
# when the build enables FFT (ERF_ENABLE_FFT).
#=============================================================================
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(ERF_RANS_PYTHON "${Python3_EXECUTABLE}")
else()
    set(ERF_RANS_PYTHON "python3")
endif()

function(add_test_rans TEST_NAME CASE_DIR INPUT_FILE NSTEPS CHECK_SCRIPT)
    set(options )
    set(oneValueArgs "RUNTIME_OPTIONS" "NRANKS")
    set(multiValueArgs )
    cmake_parse_arguments(ADD_TEST_RANS "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    set(_rans_root ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS)
    set(CURRENT_TEST_SOURCE_DIR ${_rans_root}/${CASE_DIR})
    set(CURRENT_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${CURRENT_TEST_BINARY_DIR})
    file(GLOB TEST_FILES "${CURRENT_TEST_SOURCE_DIR}/*")
    file(COPY ${TEST_FILES} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
    # shared plotfile reader and check helpers used by every check script
    file(GLOB _rans_py "${_rans_root}/*.py")
    file(COPY ${_rans_py} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
    file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")

    if(ERF_ENABLE_MPI)
        if("${ADD_TEST_RANS_NRANKS}" STREQUAL "")
            set(NP ${ERF_TEST_NRANKS})
        else()
            set(NP ${ADD_TEST_RANS_NRANKS})
        endif()
        set(MPI_COMMANDS "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} ${NP} ${MPIEXEC_PREFLAGS}")
    else()
        set(NP 1)
        unset(MPI_COMMANDS)
    endif()

    resolve_test_exe("" "erf_exec" TEST_EXE)

    # plotfile names carry the step number padded to five digits
    set(_step "0000${NSTEPS}")
    string(LENGTH "${_step}" _len)
    math(EXPR _start "${_len} - 5")
    string(SUBSTRING "${_step}" ${_start} 5 _step)
    set(PLTFILE "plt${_step}")

    set(RUNTIME_OPTIONS "max_step=${NSTEPS} erf.plot_int_1=${NSTEPS} erf.check_int=-1 ${ADD_TEST_RANS_RUNTIME_OPTIONS}")
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(check_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.check.log")
    # The check script's exit code is the verdict; its table is echoed into
    # the ctest output so a failure shows the measured numbers, and the tail
    # of the run log is echoed when the executable itself exits non-zero.
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_FILE} ${RUNTIME_OPTIONS} > ${test_log} 2>&1 || ( tail -n 60 ${test_log} && false ) && rm -f ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED && ( ${ERF_RANS_PYTHON} ${CURRENT_TEST_BINARY_DIR}/${CHECK_SCRIPT} --smoke ${CURRENT_TEST_BINARY_DIR}/${PLTFILE} > ${check_log} 2>&1 || touch ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED ) && cat ${check_log} && test ! -f ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "rans;regression"
        ATTACHED_FILES_ON_FAIL "${test_log};${check_log}"
    )
endfunction(add_test_rans)

# flat meshes: MLMG projection so the tests run in every build
add_test_rans(RANS_Neutral_ABL_Flat     Neutral_ABL_Flat     inputs_neutral     40  check_neutral.py    RUNTIME_OPTIONS "erf.use_fft=false")
add_test_rans(RANS_Stable_ABL_Flat      Stable_ABL_Flat      inputs_stable      40  check_stable.py     RUNTIME_OPTIONS "erf.use_fft=false")
add_test_rans(RANS_Convective_ABL_Flat  Convective_ABL_Flat  inputs_convective  40  check_convective.py RUNTIME_OPTIONS "erf.use_fft=false")
# Wall distance on a flat mesh whose bottom is at z = 300 m: the height above the bottom
# wall, not the absolute height (#4609), on a constant-dz mesh and on a stretched mesh
# whose boxes are split in z, where the upper box has no surface node of its own (#4610)
add_test_rans(RANS_WallDist_RaisedBase   Neutral_ABL_Flat     inputs_neutral     1   check_walldist.py
    RUNTIME_OPTIONS "erf.use_fft=false 'geometry.prob_lo=0 0 300' erf.input_sounding_file=input_sounding_raised 'erf.plot_vars_1=density walldist KE'")
# The stretched mesh is projected only by the hybrid FFT solver (ERF_PoissonSolve.cpp), so this case
# needs ERF_ENABLE_FFT; without it the run stops at its first projection. The solver uses FFT on
# this mesh whatever erf.use_fft says, so the option is not given.
if(ERF_ENABLE_FFT)
    add_test_rans(RANS_WallDist_RaisedBase_StretchedZSplit Neutral_ABL_Flat inputs_neutral 1 check_walldist.py
        RUNTIME_OPTIONS "'geometry.prob_lo=0 0 300' erf.input_sounding_file=input_sounding_raised 'erf.plot_vars_1=density walldist z_phys KE' erf.initial_dz=4 amr.no_box_split_dir=-1 'amr.max_grid_size=8 8 16' erf.timestepping_type=RK2")
endif()

# Runs a case twice, with OPTIONS_A and with OPTIONS_B on top of RUNTIME_OPTIONS,
# and passes both final plotfiles to the check script.
function(add_test_rans_pair TEST_NAME CASE_DIR INPUT_FILE NSTEPS CHECK_SCRIPT)
    set(options )
    set(oneValueArgs "RUNTIME_OPTIONS" "OPTIONS_A" "OPTIONS_B" "CHECK_OPTIONS" "NRANKS")
    set(multiValueArgs )
    cmake_parse_arguments(ADD_TEST_RANS_PAIR "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    set(_rans_root ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS)
    set(CURRENT_TEST_SOURCE_DIR ${_rans_root}/${CASE_DIR})
    set(CURRENT_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${CURRENT_TEST_BINARY_DIR})
    file(GLOB TEST_FILES "${CURRENT_TEST_SOURCE_DIR}/*")
    file(COPY ${TEST_FILES} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
    file(GLOB _rans_py "${_rans_root}/*.py")
    file(COPY ${_rans_py} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
    file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")

    if(ERF_ENABLE_MPI)
        if("${ADD_TEST_RANS_PAIR_NRANKS}" STREQUAL "")
            set(NP ${ERF_TEST_NRANKS})
        else()
            set(NP ${ADD_TEST_RANS_PAIR_NRANKS})
        endif()
        set(MPI_COMMANDS "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} ${NP} ${MPIEXEC_PREFLAGS}")
    else()
        set(NP 1)
        unset(MPI_COMMANDS)
    endif()

    resolve_test_exe("" "erf_exec" TEST_EXE)

    # plotfile names carry the step number padded to five digits
    set(_step "0000${NSTEPS}")
    string(LENGTH "${_step}" _len)
    math(EXPR _start "${_len} - 5")
    string(SUBSTRING "${_step}" ${_start} 5 _step)

    set(_dir ${CURRENT_TEST_BINARY_DIR})
    set(_common "max_step=${NSTEPS} erf.plot_int_1=${NSTEPS} erf.check_int=-1 ${ADD_TEST_RANS_PAIR_RUNTIME_OPTIONS}")
    set(log_a "${_dir}/${TEST_NAME}.a.log")
    set(log_b "${_dir}/${TEST_NAME}.b.log")
    set(check_log "${_dir}/${TEST_NAME}.check.log")
    # Either run's log tail is echoed if it exits non-zero; the check script's
    # exit code is the verdict and its table is echoed into the ctest output.
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${_dir}/${INPUT_FILE} ${_common} ${ADD_TEST_RANS_PAIR_OPTIONS_A} erf.plot_file_1=${_dir}/a_plt > ${log_a} 2>&1 || ( tail -n 60 ${log_a} && false ) && ${MPI_COMMANDS} ${TEST_EXE} ${_dir}/${INPUT_FILE} ${_common} ${ADD_TEST_RANS_PAIR_OPTIONS_B} erf.plot_file_1=${_dir}/b_plt > ${log_b} 2>&1 || ( tail -n 60 ${log_b} && false ) && rm -f ${_dir}/CHECK_FAILED && ( ${ERF_RANS_PYTHON} ${_dir}/${CHECK_SCRIPT} ${ADD_TEST_RANS_PAIR_CHECK_OPTIONS} ${_dir}/a_plt${_step} ${_dir}/b_plt${_step} > ${check_log} 2>&1 || touch ${_dir}/CHECK_FAILED ) && cat ${check_log} && test ! -f ${_dir}/CHECK_FAILED")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1800
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${_dir}/"
        LABELS "rans;regression"
        ATTACHED_FILES_ON_FAIL "${log_a};${log_b};${check_log}"
    )
endfunction(add_test_rans_pair)

# The buoyancy production of k must not depend on how theta is diffused: the
# convective case, run compressible with the implicit vertical solve (A) and
# with explicit vertical diffusion (B), must give the same KE to within the
# time-discretization difference. The command runs through sh, so not on Windows.
if(NOT WIN32)
    add_test_rans_pair(RANS_Convective_ABL_Flat_Buoyancy_kEqn Convective_ABL_Flat inputs_convective 40 check_implicit_explicit_ke.py
        RUNTIME_OPTIONS "erf.compressibility_type=FullyCompressible erf.use_fft=false"
        OPTIONS_A "erf.vert_implicit=true" OPTIONS_B "erf.vert_implicit=false"
        CHECK_OPTIONS "--tol 1.0e-4")
    add_test_rans_pair(RANS_Convective_ABL_Flat_Buoyancy_Deardorff Convective_ABL_Flat inputs_convective 40 check_implicit_explicit_ke.py
        RUNTIME_OPTIONS "erf.compressibility_type=FullyCompressible erf.use_fft=false erf.rans_type=None erf.les_type=Deardorff erf.plot_vars_1=density theta KE Kmv Khv"
        OPTIONS_A "erf.vert_implicit=true" OPTIONS_B "erf.vert_implicit=false"
        CHECK_OPTIONS "--tol 3.0e-4")
endif()

# Vertical shear of the k-eqn closure (erf.rans_shear_stencil, erf-model/ERF#5261): one step from
# a logarithmic wind profile with the central stencil (A) and the log-consistent one (B). The
# S of the closure is pinned to each stencil on the initial wind and, for B, to the closed form
# u*/(kappa (z + z0)); the ratio A/B in the cells 2-4 is 1.2046, 1.0588, 1.0285; and the
# difference of rho k after the step is the difference of the shear production. The cap is on
# with C_r = 10 so that the closure writes cap_ratio (from which S follows) without capping.
# The three mesh branches of erf_make_tau_terms each call the correction:
#   _LogShear            uniform layers (MeshType::ConstantDz)
#   _LogShear_Stretched  stretched layers (erf.initial_dz = 6 m, top layer 5 times the bottom one),
#                        boxes cut in z; the check reads the heights from the plotfile and leaves
#                        out the closed form and the pinned ratios (the sounding is interpolated)
#   _LogShear_Fitted     terrain-fitted mesh over flat ground (a ridge of 1e-9 m), all checks of
#                        the uniform case; needs the FFT-preconditioned projection
# The command runs through sh, so not on Windows.
if(NOT WIN32)
    set(_log_shear_common "erf.use_fft=false erf.input_sounding_file=input_sounding_log erf.rans_realizability=10 erf.plot_int_1=1")
    add_test_rans_pair(RANS_Neutral_ABL_Flat_LogShear Neutral_ABL_Flat inputs_neutral 1 check_log_shear.py
        RUNTIME_OPTIONS "${_log_shear_common} erf.fixed_dt=0.05 erf.plot_vars_1=density x_velocity y_velocity KE Kmv Lturb diss cmu cap_ratio"
        OPTIONS_A "erf.rans_shear_stencil=central" OPTIONS_B "erf.rans_shear_stencil=log_law"
        CHECK_OPTIONS "--dt 0.05 --cr 10")
    add_test_rans_pair(RANS_Neutral_ABL_Flat_LogShear_Stretched Neutral_ABL_Flat inputs_neutral 1 check_log_shear.py
        RUNTIME_OPTIONS "${_log_shear_common} erf.fixed_dt=0.02 erf.initial_dz=6 erf.vert_implicit=false amr.no_box_split_dir=-1 'amr.max_grid_size=8 8 16' erf.plot_vars_1=density x_velocity y_velocity KE Kmv Lturb diss cmu cap_ratio z_phys"
        OPTIONS_A "erf.rans_shear_stencil=central" OPTIONS_B "erf.rans_shear_stencil=log_law"
        CHECK_OPTIONS "--dt 0.02 --cr 10 --stretched")
    if(ERF_ENABLE_FFT)
        add_test_rans_pair(RANS_Neutral_ABL_Flat_LogShear_Fitted Neutral_ABL_Flat inputs_neutral 1 check_log_shear.py
            RUNTIME_OPTIONS "${_log_shear_common} erf.fixed_dt=0.02 erf.terrain_type=StaticFittedMesh erf.terrain_smoothing=0 erf.wall_dist_type=terrain_height prob.custom_terrain_type=WoA prob.dir=0 prob.hmax=1e-9 prob.L=500 erf.plot_vars_1=density x_velocity y_velocity KE Kmv Lturb diss cmu cap_ratio"
            OPTIONS_A "erf.rans_shear_stencil=central" OPTIONS_B "erf.rans_shear_stencil=log_law"
            CHECK_OPTIONS "--dt 0.02 --cr 10")
    endif()
endif()

# The check scripts' own pass/fail logic: kind = "range" accepted half a band
# width outside the band, so every band check was looser than it reads.
# Pure Python, no ERF run.
#
# Registered only when CMake actually found an interpreter: this is the one
# test with the "unit" label that is not a built binary, and "ctest -L unit"
# runs in the gcc, macos, ci and windows workflows. Without the guard,
# ERF_RANS_PYTHON falls back to the bare name "python3" and a configuration
# that has no such executable on PATH fails the whole unit stage on a test
# that exercises no ERF code.
if(Python3_Interpreter_FOUND)
    add_test(RANS_Checks_SelfTest ${ERF_RANS_PYTHON}
        ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/test_rans_checks.py)
    set_tests_properties(RANS_Checks_SelfTest
        PROPERTIES
        TIMEOUT 60
        PROCESSORS 1
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS"
        LABELS "rans;unit")
endif()
# Terrain-following inflow profiles on flat ground: one deck run with
# xlo.dirichlet_file and again with the equivalent xlo.inflow_profile file must
# give identical plotfiles, since the level-indexed lookup and the
# height-above-ground lookup coincide when the ground is on the floor.
function(add_test_inflow_profile_parity TEST_NAME CASE_DIR INPUT_FILE NSTEPS OPTIONS_DIRICHLET OPTIONS_PROFILE)
    set(_rans_root ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS)
    set(CURRENT_TEST_SOURCE_DIR ${_rans_root}/${CASE_DIR})
    set(CURRENT_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${CURRENT_TEST_BINARY_DIR})
    file(GLOB TEST_FILES "${CURRENT_TEST_SOURCE_DIR}/*")
    file(COPY ${TEST_FILES} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")

    if(ERF_ENABLE_MPI)
        set(NP ${ERF_TEST_NRANKS})
        set(MPI_COMMANDS "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} ${NP} ${MPIEXEC_PREFLAGS}")
    else()
        set(NP 1)
        unset(MPI_COMMANDS)
    endif()

    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(_step "0000${NSTEPS}")
    string(LENGTH "${_step}" _len)
    math(EXPR _start "${_len} - 5")
    string(SUBSTRING "${_step}" ${_start} 5 _step)

    set(_dir ${CURRENT_TEST_BINARY_DIR})
    set(_common "max_step=${NSTEPS} erf.plot_int_1=${NSTEPS} erf.check_int=-1")
    # the plotfiles of an earlier pass are removed first; a failing run or
    # comparison prints the tail of its log
    set(test_command sh -c "rm -rf ${_dir}/plt_dirichlet${_step} ${_dir}/plt_profile${_step} && ( ${MPI_COMMANDS} ${TEST_EXE} ${_dir}/${INPUT_FILE} ${_common} erf.plot_file_1=plt_dirichlet ${OPTIONS_DIRICHLET} > ${_dir}/dirichlet_file.log 2>&1 || ( tail -n 40 ${_dir}/dirichlet_file.log && false ) ) && ( ${MPI_COMMANDS} ${TEST_EXE} ${_dir}/${INPUT_FILE} ${_common} erf.plot_file_1=plt_profile ${OPTIONS_PROFILE} > ${_dir}/inflow_profile.log 2>&1 || ( tail -n 40 ${_dir}/inflow_profile.log && false ) ) && ( ${FCOMPARE_EXE} --abort_if_not_all_found -r 0.0 --abs_tol 0.0 ${_dir}/plt_dirichlet${_step} ${_dir}/plt_profile${_step} > ${_dir}/fcompare.log 2>&1 || ( cat ${_dir}/fcompare.log && false ) )")

    add_test(NAME ${TEST_NAME} COMMAND ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1800
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "rans;regression"
        ATTACHED_FILES_ON_FAIL "${_dir}/dirichlet_file.log;${_dir}/inflow_profile.log;${_dir}/fcompare.log"
    )
endfunction(add_test_inflow_profile_parity)

# erf.input_sounding_theta_above_ground over the incline (compressible, so in
# every build): theta must start above the local ground as on the inflow face,
# and the same deck with the flag off must not pass that check
add_test_rans(InflowProfile_ThetaAboveGround         Terrain_Inflow_Profile inputs_theta 4 check_theta_above_ground.py)
add_test_rans(InflowProfile_ThetaAboveGround_FlagOff Terrain_Inflow_Profile inputs_theta 4 check_theta_flag_off.py
              RUNTIME_OPTIONS "erf.input_sounding_theta_above_ground=false")

# xlo.inflow_profile over idealized terrain (Exec/CanonicalTests/Canonical_RANS/Terrain_Inflow_Profile,
# README.md): after 60 steps the first column follows the log law at the height above the
# local ground, much better than at absolute height or by level. The terrain-fitted
# projection is GMRES with the FFT preconditioner, so these need an FFT build.
if(ERF_ENABLE_FFT)
    add_test_rans(RANS_InflowProfile_Plateau    Terrain_Inflow_Profile inputs_inflow 60 check_inflow_profile.py
                  RUNTIME_OPTIONS "erf.terrain_file_name=terrain_plateau.txt")
    add_test_rans(RANS_InflowProfile_Incline    Terrain_Inflow_Profile inputs_inflow 60 check_inflow_profile.py
                  RUNTIME_OPTIONS "erf.terrain_file_name=terrain_incline.txt")
    add_test_rans(RANS_InflowProfile_Decline    Terrain_Inflow_Profile inputs_inflow 60 check_inflow_profile.py
                  RUNTIME_OPTIONS "erf.terrain_file_name=terrain_decline.txt")
    add_test_rans(RANS_InflowProfile_CrossRidge Terrain_Inflow_Profile inputs_inflow 60 check_inflow_profile.py
                  RUNTIME_OPTIONS "erf.terrain_file_name=terrain_crossridge.txt")
    add_test_rans(RANS_InflowProfile_CrossRidge_File Terrain_Inflow_Profile inputs_inflow 60 check_inflow_profile.py
                  RUNTIME_OPTIONS "erf.terrain_file_name=terrain_crossridge.txt xlo.inflow_profile=file xlo.inflow_profile_file=inflow_profile_crossridge.txt")
    add_test_inflow_profile_parity(RANS_InflowProfile_Parity_Flat Terrain_Inflow_Profile inputs_parity 60
                                   "xlo.dirichlet_file=inflow_levels_flat.txt"
                                   "xlo.inflow_profile=file xlo.inflow_profile_file=inflow_profile_flat.txt")
endif()

# The same dirichlet_file over the incline, whose ground is 150 m up on the inflow face, must
# stop: the file's values sit at the flat-grid heights, not at the face's (erf-model/ERF#5391).
# The check is the first thing InitData_post does, before the initial projection, so this
# needs no FFT build.
add_test_abort(RANS_InflowProfile_DirichletFileOverTerrain
               ${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/Canonical_RANS/Terrain_Inflow_Profile inputs_parity
               "xlo.dirichlet_file cannot be used where the terrain moves the face's levels"
               "xlo.dirichlet_file=inflow_levels_flat.txt erf.terrain_file_name=terrain_incline.txt")

# Long-tail stable mixing of the closure (erf.rans_long_tail_length): the stable flat run
# from a sounding with shear in the stratified layer, without (A) and with lambda = 30 m (B); Kmv and Khv are pinned to rho max(cmu sqrt(k) l, K_m)
# and rho max(cmu' sqrt(k) l, K_h) cell by cell, K_m and K_h from the published ECMWF form with
# the stored N^2 and S, which are compared with the plotted profiles; the mixing must be
# active in B. The command runs through sh.
if(NOT WIN32)
    # Kmv and Khv are pinned to round-off: 1e-9 relative in double, 1e-5 in single precision
    if(ERF_PRECISION STREQUAL "SINGLE")
        set(_long_tail_rtol 1.0e-5)
    else()
        set(_long_tail_rtol 1.0e-9)
    endif()
    add_test_rans_pair(RANS_Stable_ABL_Flat_LongTail Stable_ABL_Flat inputs_stable 40 check_long_tail.py
        RUNTIME_OPTIONS "erf.use_fft=false erf.input_sounding_file=input_sounding_shear erf.plot_vars_1=density x_velocity y_velocity theta Kmv Khv Lturb diss cmu cmu_prime walldist lt_N2 lt_shear"
        OPTIONS_A "erf.rans_long_tail_length=0" OPTIONS_B "erf.rans_long_tail_length=30"
        CHECK_OPTIONS "--lambda 30 --rtol ${_long_tail_rtol}")
endif()
if(ERF_ENABLE_FFT)
    # terrain-fitted mesh (FFT-preconditioned projection): wall distance against
    # the exact ridge distance, and the same deck flattened (prob.hmax = 1e-6)
    # against the analytic height, each with the terrain_height and Poisson paths
    add_test_rans(RANS_Neutral_Hill_2D        Neutral_Hill_2D      inputs_hill        40  check_hill.py)
    add_test_rans(RANS_Neutral_Hill_2D_Poisson Neutral_Hill_2D     inputs_hill        40  check_hill.py RUNTIME_OPTIONS "erf.wall_dist_type=poisson")
    add_test_rans(RANS_Flat_Fitted_2D         Neutral_Hill_2D      inputs_hill        40  check_flat_fitted.py RUNTIME_OPTIONS "prob.hmax=1e-6")
    add_test_rans(RANS_Flat_Fitted_2D_Poisson Neutral_Hill_2D      inputs_hill        40  check_flat_fitted.py RUNTIME_OPTIONS "prob.hmax=1e-6 erf.wall_dist_type=poisson")
    # Realizability cap of the closure (erf.rans_realizability): the ridge run
    # without the cap (A) and with C_r = Cmu0^2 (B); the capped Kmv and Khv are
    # pinned to the closed form rho cmu sqrt(k) l / max(cap_ratio, 1) cell by cell (k of the
    # closure recovered from diss, which the same kernel writes)
    # and the cap must be active somewhere in B. The command runs through sh.
    if(NOT WIN32)
        add_test_rans_pair(RANS_Neutral_Hill_2D_Realizability Neutral_Hill_2D inputs_hill 40 check_realizability.py
            RUNTIME_OPTIONS "erf.plot_vars_1=density Kmv Khv Lturb diss cmu cmu_prime cap_ratio"
            OPTIONS_A "erf.rans_realizability=0" OPTIONS_B "erf.rans_realizability=0.309"
            CHECK_OPTIONS "--cr 0.309")
    endif()
    add_test_rans(RANS_Neutral_Hill_3D        Neutral_Hill_3D      inputs_hill3d      40  check_hill3d.py)
    add_test_rans(RANS_Neutral_Hill_3D_Poisson Neutral_Hill_3D     inputs_hill3d      40  check_hill3d.py RUNTIME_OPTIONS "erf.wall_dist_type=poisson")
endif()

#=============================================================================
# MOST reference height on flat stretched meshes
#
# run_most_zref.py runs one flat stretched column through the terrain-fitted,
# interpolated and no-terrain MOST lookups plus a uniform 10 m column, and
# checks u* against the log law at the reported reference height and the
# stretched column against the uniform one.  Its exit code is the verdict.
#=============================================================================
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    set(ERF_MOST_ZREF_PYTHON "${Python3_EXECUTABLE}")
else()
    set(ERF_MOST_ZREF_PYTHON "python3")
endif()

function(add_test_most_zref TEST_NAME)
    set(CURRENT_TEST_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/test_files/${TEST_NAME})
    set(CURRENT_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${CURRENT_TEST_BINARY_DIR})
    file(GLOB TEST_FILES "${CURRENT_TEST_SOURCE_DIR}/*")
    file(COPY ${TEST_FILES} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")

    # 4x4 columns: one rank
    if(ERF_ENABLE_MPI)
        set(MPI_COMMANDS "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}")
    else()
        unset(MPI_COMMANDS)
    endif()

    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(test_command sh -c "rm -f ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED && ( ${ERF_MOST_ZREF_PYTHON} ${CURRENT_TEST_BINARY_DIR}/run_most_zref.py --exe ${TEST_EXE} --mpi-cmd '${MPI_COMMANDS}' --workdir ${CURRENT_TEST_BINARY_DIR}/runs > ${test_log} 2>&1 || touch ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED ) && cat ${test_log} && test ! -f ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${test_log}"
    )
endfunction(add_test_most_zref)

add_test_most_zref(MOST_Zref_Stretched)

# The reference height must exceed the roughness length in every column: with the
# default (the first cell center, 5 m on this column) a 6 m roughness stops at start-up
add_test_abort(MOST_Zref_BelowRoughness
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/MOST_Zref_Stretched
               MOST_Zref_Stretched.i
               "must exceed erf.most.z0"
               "erf.most.z0=6.0")

# Immersed-boundary surface energy balance on the faces of a height-map cube
# (prognostic skin, slab conduction, heat flux into the air), 40 steps.
add_test_r(IBSEB_Cube                        ""  "erf_exec" "plt00040")

# The same deck for one step, for its EB build. The single-precision CI job runs it, since in
# single precision the face-centered EB factories met a face with more than two cuts
# (erf-model/ERF#5006).
add_test_eb_build(IBSEB_Cube_EBBuild
                  ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
                  IBSEB_Cube.i)

# The clear-sky sun's diffuse share must lie in [0, 1] and its solar constant be positive:
# one value past each end of the share, and a zero solar constant, stop at start-up
# (erf-model/ERF#4655).
add_test_abort(IBSEB_DiffuseCoeffAboveOne
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
               IBSEB_Cube.i
               "erf.ibseb.sw_diffuse_coeff must be in"
               "erf.ibseb.sun_mode=solar erf.ibseb.sw_diffuse_coeff=1.5")
add_test_abort(IBSEB_DiffuseCoeffNegative
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
               IBSEB_Cube.i
               "erf.ibseb.sw_diffuse_coeff must be in"
               "erf.ibseb.sun_mode=solar erf.ibseb.sw_diffuse_coeff=-0.1")
add_test_abort(IBSEB_SolarConstantZero
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
               IBSEB_Cube.i
               "erf.ibseb.solar_constant must be"
               "erf.ibseb.sun_mode=solar erf.ibseb.solar_constant=0.0")
# The sun floor of the ray map's halo must lie in (0, 90) deg (erf-model/ERF#4020).
add_test_abort(IBSEB_SunFloorZero
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
               IBSEB_Cube.i
               "erf.ibseb.sun_min_elev_deg must be in"
               "erf.ibseb.sun_min_elev_deg=0.0")
add_test_abort(IBSEB_SunFloorNinety
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
               IBSEB_Cube.i
               "erf.ibseb.sun_min_elev_deg must be in"
               "erf.ibseb.sun_min_elev_deg=90.0")
add_test_abort(IBSEB_GridSplitInZ
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_RefinedLevels
               IBSEB_RefinedLevels.i
               "erf.ibseb.enable does not support grids split in z: level 1"
               "amr.no_box_split_dir=-1 'amr.max_grid_size_z=16 8' erf.timestepping_type=RK3_NoSubstepping 'erf.vert_implicit_fac=0 0 0'")

# The balance on two levels (Tests/RunIBSEBRefinedLevels.cmake): a cube on level 1 and a
# tower outside it, whose shadow the cube's level-1 faces must find through level 0's
# column map; the level-1 face dumps, and the refinement-box script's verdicts on the
# deck's box and on one cut through the cube. Then the start-up aborts: a refined level
# whose edge cuts a building (one level 0 resolves, and one only level 1 does), the faces on their own sun under the two-stream radiation
# (sun_mode = solar, or a fixed two-stream sun the faces do not share), and
# sun_mode = two_stream without it; IBSEB_TwoStreamSunRun runs that deck and checks the sun.
function(add_test_ibseb_refined_levels TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_ibseb_refined_levels.py"
        "-DBOX_SCRIPT=${PROJECT_SOURCE_DIR}/Exec/CanonicalTests/SEB/ibseb_refinement_box.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunIBSEBRefinedLevels.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/cube_only/simulation.log;${CURRENT_TEST_BINARY_DIR}/both/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_ibseb_refined_levels)

# The faces on the two-stream sun in a run (Tests/RunIBSEBTwoStreamSun.cmake).
function(add_test_ibseb_two_stream_sun TEST_NAME TEST_FILES_DIR)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_ibseb_two_stream_sun.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunIBSEBTwoStreamSun.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/run/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_ibseb_two_stream_sun)

# The building faces taking their radiation from the two-stream columns
# (erf.ibseb.radiation = two_stream; Tests/RunIBSEBTwoStreamProvider.cmake). Under a
# transparent sky the faces get what the faces' own clear-sky radiation gives for that sky;
# under an absorbing sky each face gets the exact beam and reflected light at its height, on
# one level and on two (level 1 refined in z too); a scattering sky adds diffuse light and
# leaves the beam alone; at night the faces get no sunlight; a restart keeps the reports.
# A shallow refined level also receives interpolated canopy forcing from the coarse-level
# sweep. Then the start-up aborts: no two-stream radiation, its shortwave off, its longwave
# off with lw_mode = two_stream, lw_mode = two_stream without the two-stream radiation,
# and inputs of the faces' own clear-sky radiation given with it.
function(add_test_ibseb_two_stream_provider TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DTWO_LEVEL_INPUT=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider/IBSEB_TwoStreamProviderTwoLevel.i"
        "-DTWO_LEVEL_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_RefinedLevels"
        "-DPRECISION=${ERF_PRECISION}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_ibseb_two_stream_provider.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunIBSEBTwoStreamProvider.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/two_stream/simulation.log;${CURRENT_TEST_BINARY_DIR}/prescribed/simulation.log;${CURRENT_TEST_BINARY_DIR}/absorbing/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering/simulation.log;${CURRENT_TEST_BINARY_DIR}/night/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level_clear/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level_absorbing/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_ibseb_two_stream_provider)

# The two-stream columns and their ground balance seeing the buildings
# (erf.ibseb.two_stream_buildings; Tests/RunIBSEBTwoStreamBuildings.cmake): the ground
# shadow against the buildings' geometry (one level and two, the tower outside the refined
# level shading it), the ground balance's shortwave sunlit, shaded and under the buildings
# under clear, absorbing and scattering skies, the footprints held, no heating in solid
# cells (on a refined patch whose rates are interpolated too), the input off, the ground
# balance on its fixed shortwave (no shadow cast), a restart and the night. Then the
# start-up checks: the input without the two-stream radiation, and with a land model.
function(add_test_ibseb_two_stream_buildings TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DPROVIDER_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider"
        "-DTWO_LEVEL_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_RefinedLevels"
        "-DPRECISION=${ERF_PRECISION}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_ibseb_two_stream_buildings.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunIBSEBTwoStreamBuildings.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/clear/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/absorbing/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering/simulation.log;${CURRENT_TEST_BINARY_DIR}/off/simulation.log;${CURRENT_TEST_BINARY_DIR}/night/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/nested/simulation.log;${CURRENT_TEST_BINARY_DIR}/fixed_sw/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_ibseb_two_stream_buildings)

# erf.ibseb.ground_sky_view: the two-stream ground balance beside the buildings. The walls'
# share of the ground's view and the ground's shortwave and longwave against sums made from
# the face dumps and the geometry; one rank against several; a restart; two levels.
function(add_test_ibseb_ground_sky_view TEST_NAME)
    set(TEST_FILES_DIR IBSEB_TwoStreamBuildings)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/IBSEB_TwoStreamBuildings.i"
        "-DPROVIDER_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider"
        "-DTWO_LEVEL_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_RefinedLevels"
        "-DPRECISION=${ERF_PRECISION}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_ibseb_ground_sky_view.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunIBSEBGroundSkyView.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/clear_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/clear_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/serial/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/seam/simulation.log;${CURRENT_TEST_BINARY_DIR}/seam_serial/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_ibseb_ground_sky_view)

# erf.ibseb.two_stream_roofs: the two-stream column under a building starts on the building's
# roof. The roofs' diffuse light and the outgoing longwave over the building against column
# solvers written again in Python on the shorter column; nothing else changes in the first
# step; one rank against several; a restart; two levels.
function(add_test_ibseb_two_stream_roofs TEST_NAME)
    set(TEST_FILES_DIR IBSEB_TwoStreamBuildings)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/IBSEB_TwoStreamBuildings.i"
        "-DPROVIDER_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider"
        "-DTWO_LEVEL_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_RefinedLevels"
        "-DPRECISION=${ERF_PRECISION}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_ibseb_two_stream_roofs.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunIBSEBTwoStreamRoofs.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/clear_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/clear_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/shadow_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/serial/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_ibseb_two_stream_roofs)

# The direct beam the ground reflects onto the building faces through the sunlit part of
# each face's ground view (erf.ibseb.ground_view_shadow; Tests/RunIBSEBGroundViewShadow.cmake),
# on the cube of Tests/test_files/IBSEB_TwoStreamProvider: the sunlit part of every face's
# ground view against a count from the buildings' geometry, for two suns; the reflected
# light with the faces' own radiation and with the two-stream columns under transparent,
# absorbing and scattering skies, with the input on and off; one rank against several; a
# restart; and two levels, a tower outside the refined level shading the ground its faces see.
function(add_test_ibseb_ground_view_shadow TEST_NAME)
    set(TEST_FILES_DIR IBSEB_TwoStreamProvider)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/IBSEB_TwoStreamProvider.i"
        "-DTWO_LEVEL_FILES=${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_RefinedLevels"
        "-DPRECISION=${ERF_PRECISION}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_ibseb_ground_view_shadow.py"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunIBSEBGroundViewShadow.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/prescribed_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/prescribed_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/serial/simulation.log;${CURRENT_TEST_BINARY_DIR}/low_sun/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_stream_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/absorbing_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/absorbing_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/scattering_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level_off/simulation.log;${CURRENT_TEST_BINARY_DIR}/two_level_on/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
endfunction(add_test_ibseb_ground_view_shadow)

if(ERF_ENABLE_MPI AND NOT WIN32)
  if(NOT "${ERF_TEST_PYTHON}" STREQUAL "")
    add_test_ibseb_refined_levels(IBSEB_RefinedLevels)
    add_test_ibseb_two_stream_sun(IBSEB_TwoStreamSunRun IBSEB_TwoStreamSun)
    add_test_ibseb_two_stream_provider(IBSEB_TwoStreamProvider)
    add_test_ibseb_two_stream_buildings(IBSEB_TwoStreamBuildings)
    add_test_ibseb_ground_view_shadow(IBSEB_GroundViewShadow)
    add_test_ibseb_ground_sky_view(IBSEB_GroundSkyView)
    add_test_ibseb_two_stream_roofs(IBSEB_TwoStreamRoofs)
  endif()
  # erf.ibseb.two_stream_buildings acts only on the two-stream radiation: given without a
  # radiation model the run stops; with another model named it warns and carries on to the
  # end of the run. With a land-surface model (SLM here) it warns that the model's own
  # ground is neither covered nor shaded, and the run carries on; given with the balance
  # off (erf.ibseb.enable = false) it warns that it is ignored.
  add_test_abort(IBSEB_TwoStreamBuildingsWithoutTwoStream
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
                 IBSEB_Cube.i
                 "erf.ibseb.two_stream_buildings acts only on the two-stream radiation.*sets no erf.radiation_model"
                 "erf.ibseb.two_stream_buildings=false")
  # erf.ibseb.ground_sky_view changes the two-stream ground balance on the sweep's fluxes:
  # with the balance on its fixed shortwave the run stops and names what the input needs.
  add_test_abort(IBSEB_GroundSkyViewWithoutFluxes
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "erf.ibseb.ground_sky_view = true needs erf.radiation_model = TwoStream.*erf.radiation.seb_use_radiation_fluxes = true"
                 "erf.ibseb.ground_sky_view=true erf.radiation.seb_use_radiation_fluxes=false")
  # erf.ibseb.two_stream_roofs changes the columns under the buildings, which the columns must
  # see, and takes the roofs from the immersed-boundary balance: without either the run stops.
  add_test_abort(IBSEB_TwoStreamRoofsWithoutBuildings
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "erf.ibseb.two_stream_roofs = true needs erf.radiation_model = TwoStream and erf.ibseb.two_stream_buildings = true, and no land-surface model"
                 "erf.ibseb.two_stream_roofs=true erf.ibseb.two_stream_buildings=false")
  add_test_abort(IBSEB_TwoStreamRoofsDisabled
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "erf.ibseb.two_stream_roofs = true needs erf.ibseb.enable = true"
                 "erf.ibseb.enable=false erf.ibseb.two_stream_roofs=true")
  # Without the immersed-boundary balance there are no faces to send anything: the run stops.
  add_test_abort(IBSEB_GroundSkyViewDisabled
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "erf.ibseb.ground_sky_view = true needs erf.ibseb.enable = true"
                 "erf.ibseb.enable=false erf.ibseb.ground_sky_view=true")
  add_test_abort(IBSEB_TwoStreamBuildingsOtherRadiation
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
                 IBSEB_Cube.i
                 "WARNING: erf.ibseb.two_stream_buildings acts only on the two-stream radiation.*so it is ignored.*AMReX .* finalized"
                 "erf.radiation_model=None erf.ibseb.two_stream_buildings=true")
  add_test_abort(IBSEB_TwoStreamBuildingsDisabled
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_Cube
                 IBSEB_Cube.i
                 "WARNING: erf.ibseb.two_stream_buildings is given but erf.ibseb.enable is off.*AMReX .* finalized"
                 "erf.ibseb.enable=false erf.ibseb.two_stream_buildings=true")
  add_test_abort(IBSEB_TwoStreamBuildingsLandModel
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "WARNING: erf.ibseb.two_stream_buildings: the land-surface model keeps its own ground.*AMReX .* finalized"
                 "erf.land_surface_model=SLM erf.moisture_model=Kessler slm.nsoil=4 slm.soil_dz=0.05 0.10 0.30 0.55 slm.landtype0=10 slm.LAI0=2.0 slm.clay0=13.0 slm.sand0=17.0 slm.sw0=0.60 0.65 0.70 0.80 slm.st0=300.0 299.8 299.5 299.0")
  add_test_abort(IBSEB_TwoStreamProviderWithoutTwoStream
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "erf.ibseb.radiation = two_stream needs erf.radiation_model = TwoStream"
                 "erf.radiation_model=None")
  add_test_abort(IBSEB_TwoStreamProviderShortwaveOff
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "erf.ibseb.radiation = two_stream needs the two-stream shortwave"
                 "erf.radiation.sw_enabled=false")
  add_test_abort(IBSEB_TwoStreamProviderLongwaveOff
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "erf.ibseb.lw_mode = two_stream needs the two-stream longwave"
                 "erf.radiation.lw_enabled=false")
  add_test_abort(IBSEB_TwoStreamProviderLwMode
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "lw_mode = two_stream needs erf.ibseb.radiation = two_stream"
                 "erf.ibseb.radiation=prescribed erf.ibseb.lw_mode=two_stream")
  add_test_abort(IBSEB_TwoStreamProviderPrescribedInputs
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "albedo_ground is not used with erf.ibseb.radiation = two_stream"
                 "erf.ibseb.albedo_ground=0.2")
  add_test_abort(IBSEB_TwoStreamProviderLwInputs
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamProvider
                 IBSEB_TwoStreamProvider.i
                 "T_ground is not used with erf.ibseb.lw_mode = two_stream"
                 "erf.ibseb.T_ground=300.0")
  # A report file from an earlier version (20 columns, no building_level0): a restart
  # appending to it must stop rather than write rows its header does not describe.
  add_test_abort(IBSEB_ReportOldColumns
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_RefinedLevels
                 IBSEB_RefinedLevels.i
                 "has another set of columns than this version writes"
                 "erf.ibseb.csv_file=old_ibseb_buildings.csv")
  add_test_abort(IBSEB_TwoStreamSunSolar
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamSun
                 IBSEB_TwoStreamSun.i
                 "the faces need erf.ibseb.sun_mode = two_stream"
                 "erf.ibseb.sun_mode=solar")
  add_test_abort(IBSEB_TwoStreamSunWithoutTwoStream
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamSun
                 IBSEB_TwoStreamSun.i
                 "sun_mode = two_stream needs erf.radiation_model = TwoStream"
                 "erf.radiation_model=None")
  add_test_abort(IBSEB_TwoStreamSunNoDate
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamSun
                 IBSEB_TwoStreamSunNoDate.i
                 "sun_mode = two_stream: the two-stream sun follows the calendar and no start date"
                 "")
  add_test_abort(IBSEB_TwoStreamSunSolarInputs
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamSun
                 IBSEB_TwoStreamSun.i
                 "latitude_deg is not used with erf.ibseb.sun_mode = two_stream"
                 "erf.ibseb.latitude_deg=40.0")
  add_test_abort(IBSEB_TwoStreamSunFixed
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/IBSEB_TwoStreamSun
                 IBSEB_TwoStreamSun.i
                 "the two-stream sun is fixed"
                 "erf.fixed_solar_zenith_angle=0.5")
endif()

# The cube through a checkpoint at step 17, to step 40. A restart rebuilds the
# immersed forcing's blanking rather than reading it back; it rebuilt it without
# clearing the almost-fluid cells (eb2.small_volfrac), so the restarted run forced
# cells the straight run leaves alone (2e-4 in terrain_IB_mask, 6e-5 m/s in u, 8e-6 K
# in the face skin temperatures). The deck plots no velocities, so they are added
# here. Each test launches the deck three times, so both pass a RUN_TIMEOUT: 600 s
# is the whole budget of the single 40-step IBSEB_Cube run (and half of what the
# two-level IBSEB_RefinedLevels test gets for two runs of two steps, the view
# factors being what costs), and the default watchdog would cut the legs off
# looking like a parity failure rather than a timeout.
# IBSEB_RefinedLevels_Restart does the same on the two levels of the
# IBSEB_RefinedLevels deck (a cube on level 1, a tower outside it); its face dumps go
# to a plain file name, since the deck's faces/ directory does not exist in the
# runner's legs. It compares at zero tolerance like the one-level case. It used to be
# held at 1e-8 relative because the restart leg writes a plotfile at the restart step
# and the straight leg does not, and on two levels that moved the solution at round-off
# (issue 4224: the coarse/fine momentum conversion read density ghost cells nothing had
# filled yet, so whichever call last wrote them decided the interface momenta). With
# that fixed the two legs agree bit for bit, which is what a restart owes.
# The runner is a cmake -P script (MPI, not Windows).
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(IBSEB_Cube_Restart IBSEB_Cube 17 40
    COMMON_OPTIONS "erf.plot_vars_1=density x_velocity y_velocity z_velocity theta terrain_IB_mask ibseb_nfaces ibseb_tskin ibseb_sw_abs ibseb_lw_net ibseb_H ibseb_G"
    RUN_TIMEOUT 900
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(IBSEB_RefinedLevels_Restart IBSEB_RefinedLevels 7 20
    COMMON_OPTIONS "erf.ibseb.dump_faces_file=faces_set erf.plot_vars_1=density x_velocity y_velocity z_velocity theta terrain_IB_mask ibseb_nfaces ibseb_tskin ibseb_sw_abs ibseb_lw_net ibseb_H ibseb_G"
    RUN_TIMEOUT 1200
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# Writing a 3D plotfile must not change the solution, which on two levels it did: the
# momentum conversion at the start of FillPatchFineLevel read the density one cell
# outside every valid box, and nothing had filled those cells that step, so a run that
# wrote a plotfile (which fills them) and a run that did not diverged from the next step
# on (issue 4224). One deck, two plot cadences, compared at zero tolerance -- the same
# standard the station-sampling parity tests below hold their diagnostic to. The
# buildings are left on because that is where the signal is largest: before the fix this
# fails by 2.0e-9 in u on level 0 and 6.0e-9 on level 1 by step 10, against 1.5e-13 with
# erf.buildings_type=None. REQUIRE_ON_FILE is the plotfile only the dense cadence writes,
# so a typo in the option cannot leave the two legs identical and pass while testing
# nothing.
#
# The two legs run in subdirectories of the deck's directory, so its input files are
# one level up, as for the InputSounding parity tests below.
add_test_option_parity(IBSEB_RefinedLevels_PlotCadenceParity IBSEB_RefinedLevels "plt00010"
    COMMON_OPTIONS "erf.ibseb.enable=false erf.input_sounding_file=../input_sounding erf.buildings_file_name=../cube_and_tower_10m.txt max_step=10 erf.check_int=-1 erf.plot_vars_1=density x_velocity y_velocity z_velocity theta pressure"
    OFF_OPTIONS "erf.plot_int_1=10"
    ON_OPTIONS  "erf.plot_int_1=1"
    REQUIRE_ON_FILE "plt00005/Header"
    RUN_TIMEOUT 900)
add_test_r(PBL_IBAware_MRF_Smoothing         ""  "erf_exec" "plt00010")

#=============================================================================
# Inflow perturbations
#=============================================================================

# The inflow perturbations keep one mean wind, one refresh interval, one net-zero
# correction and (for CPM) one random value per perturbation box, and key the
# per-cell random values to the global cell index, so the answer must not depend
# on the decomposition (#4317).  The 3-cell perturbation boxes straddle the 8-cell
# grid boxes of the split run, and they refresh within the 30 steps.  The runs
# are made in subdirectories, so the profiles are given with their full paths.
foreach(_tp_type Direct CPM)
    set(_tp_test TurbPert_${_tp_type}_BoxParity)
    set(_tp_dir "${CMAKE_CURRENT_BINARY_DIR}/test_files/${_tp_test}")
    add_test_box_parity(${_tp_test} TurbPert_BoxParity "plt00030"
        COMMON_OPTIONS "erf.perturbation_type=${_tp_type} ylo.dirichlet_file=${_tp_dir}/stable_inflow.txt erf.input_sponge_file=${_tp_dir}/stable_sponge.txt erf.input_sounding_file=${_tp_dir}/stable_sounding.txt"
        REFERENCE_OPTIONS "amr.max_grid_size=1024"
        SPLIT_OPTIONS "amr.max_grid_size=8")
endforeach()

#=============================================================================
# Station time-series output
#=============================================================================

# A station series is an interpolation from whichever level and whichever box
# happens to cover the point, so the two things most likely to break it are a
# change of decomposition and a restart.  Both are checked against the run that
# does it in one piece.  Center.dat is the series compared because it is the one
# that varies: the stations in the still air away from the bubble would compare
# a constant against a constant.  The series print ten significant digits, so
# that is what must agree.
add_test_box_parity(StationSampling_BoxParity StationSampling "plt00010"
    COMMON_OPTIONS ""
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=32 amr.max_grid_size_y=2 amr.max_grid_size_z=64"
    DATALOG "Output_Stations/Center.dat"
    DATALOG_SIGDIGITS 10)

add_test_restart_parity(StationSampling_Restart StationSampling 4 10
    DATALOG "Output_Stations/Center.dat"
    DATALOG_SIGDIGITS 10)

# The docs say a run with station output turned on gives the same answer as one without,
# and the sampler is built so that it does: it asks BuildPlot3DScratch not to average the
# microphysics state down.  What it still does at every sampled step is fillpatch the state
# on every level up to the highest one a station is on, re-point the qmoist pointers, and
# fill the requested variables over whole levels, so the claim is not free and is tested
# rather than asserted.  Each test runs the same deck with the stations off and on and
# requires the plotfile to be identical bit for bit, not to a tolerance: a diagnostic that
# moves the answer at all is a bug.  The two decks below cover the dry AMR path and the
# surface-layer path.
#
# AMR, dry: the one of the two whose station resolves to level 1, so it is the case
# that exercises FillPatchFineLevel.  The deck's own stations are switched off with
# erf.do_station_sampling for the off leg.
add_test_option_parity(StationSampling_AnswerParity StationSampling "plt00010"
    OFF_OPTIONS "erf.do_station_sampling=false"
    ON_OPTIONS  "erf.Center.field=theta magvel vorticity_x vorticity_y vorticity_z pressure"
    REQUIRE_ON_FILE "Output_Stations/Center.dat")

# Surface layer: u_star and t_star are 2D diagnostics of the MOST path, so the on leg reads
# what the surface layer computed as well as the 3D state.
add_test_option_parity(StationSampling_AnswerParity_MOST ABL_MOST "plt00010"
    OFF_OPTIONS "erf.do_station_sampling=false"
    ON_OPTIONS  "erf.station_names=T erf.station_sampling_interval=1 erf.T.field=theta magvel vorticity_z pressure u_star t_star erf.T.x=500 erf.T.y=500 erf.T.height_agl=8.0 100.0"
    REQUIRE_ON_FILE "Output_Stations/T.dat")

# Start times of the line, plane and station samplers (erf.line_sampling_start_time,
# erf.plane_sampling_start_time, erf.station_sampling_start_time): a sampler writes nothing
# before its start time, and from then on what a run without a start time writes at the same
# steps (Tests/RunSamplerStartTime.cmake).  The deck is run without and with the start times
# in START_OPTIONS.  LINE_STEPS_REF, PLANE_STEPS_REF and STATION_ROWS_REF are what the first
# run must write, and LINE_STEPS, PLANE_STEPS and STATION_ROWS what the second must, the
# station rows being those of the first run from STATION_START_TIME on.  PLTFILE must be
# identical in both.
function(add_test_sampler_start_time TEST_NAME TEST_FILES_DIR PLTFILE)
    set(oneValueArgs "COMMON_OPTIONS" "START_OPTIONS" "LINE_NAME" "LINE_STEPS_REF" "LINE_STEPS"
                     "PLANE_NAME" "PLANE_STEPS_REF" "PLANE_STEPS"
                     "STATION_FILE" "STATION_START_TIME" "STATION_ROWS_REF" "STATION_ROWS")
    cmake_parse_arguments(ADD_TEST_SST "" "${oneValueArgs}" "" ${ARGN})
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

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
        "-DPLTFILE=${PLTFILE}"
        "-DRUN_TIMEOUT=600"
        "-DCOMMON_OPTIONS=${ADD_TEST_SST_COMMON_OPTIONS}"
        "-DSTART_OPTIONS=${ADD_TEST_SST_START_OPTIONS}"
        "-DLINE_NAME=${ADD_TEST_SST_LINE_NAME}"
        "-DLINE_STEPS_REF=${ADD_TEST_SST_LINE_STEPS_REF}"
        "-DLINE_STEPS=${ADD_TEST_SST_LINE_STEPS}"
        "-DPLANE_NAME=${ADD_TEST_SST_PLANE_NAME}"
        "-DPLANE_STEPS_REF=${ADD_TEST_SST_PLANE_STEPS_REF}"
        "-DPLANE_STEPS=${ADD_TEST_SST_PLANE_STEPS}"
        "-DSTATION_FILE=${ADD_TEST_SST_STATION_FILE}"
        "-DSTATION_START_TIME=${ADD_TEST_SST_STATION_START_TIME}"
        "-DSTATION_ROWS_REF=${ADD_TEST_SST_STATION_ROWS_REF}"
        "-DSTATION_ROWS=${ADD_TEST_SST_STATION_ROWS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunSamplerStartTime.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1500
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;station"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/ref/simulation.log;${CURRENT_TEST_BINARY_DIR}/start/simulation.log;${CURRENT_TEST_BINARY_DIR}/parity.log")
endfunction(add_test_sampler_start_time)

# The deck of the station tests with a vertical line and a horizontal plane added, at a time
# step of 0.125 s (the deck's own is lowered to its CFL limit, which is not a round number):
# ten steps, and without start times the line is written every 2 steps, the plane every
# 0.375 s (steps 3, 6 and 9) and the stations every step from the initial condition on.  Each
# sampler has its own start time.  The line's, 0.5 s, is a time the line is written at (step
# 4), and that sample stays.  The plane's, 0.625 s (step 5), is between two of its times: the
# next sample is at step 6 as before, not at step 5 or 8.  The stations', 0.5625 s, is
# between steps 4 and 5.
add_test_sampler_start_time(SamplerStartTime StationSampling "plt00010"
    COMMON_OPTIONS "erf.fixed_dt=0.125 erf.fixed_fast_dt=0.03125 erf.do_line_sampling=1 erf.line_sampling_interval=2 erf.sample_line_lo=128 2 0 erf.sample_line_hi=128 2 63 erf.sample_line_dir=2 erf.do_plane_sampling=1 erf.plane_sampling_per=0.375 erf.plane_sampling_max_level=0 erf.sample_plane_lo=-6400.0 0.0 550.0 erf.sample_plane_hi=6400.0 100.0 550.0 erf.sample_plane_dir=2"
    START_OPTIONS "erf.line_sampling_start_time=0.5 erf.plane_sampling_start_time=0.625 erf.station_sampling_start_time=0.5625"
    LINE_NAME "plt_line_00000" LINE_STEPS_REF "2 4 6 8 10" LINE_STEPS "4 6 8 10"
    PLANE_NAME "plt_plane_00000" PLANE_STEPS_REF "3 6 9" PLANE_STEPS "6 9"
    STATION_FILE "Output_Stations/Center.dat" STATION_START_TIME 0.5625 STATION_ROWS_REF 11 STATION_ROWS 6)

# A restart from a checkpoint written before the start time of the stations (step 3, 0.375 s):
# the run before it wrote no station file, and the restarted run must begin the series at the
# start time, as the run in one piece does, without the row at the initial condition.
add_test_restart_parity(StationSampling_StartTime_Restart StationSampling 3 10
    COMMON_OPTIONS "erf.fixed_dt=0.125 erf.fixed_fast_dt=0.03125 erf.station_sampling_start_time=0.5625"
    DATALOG "Output_Stations/Center.dat"
    DATALOG_SIGDIGITS 10)

# Earth-relative station winds (#4496): u_east, v_north, wind_speed and wind_dir are the
# station's interpolated x_velocity and y_velocity rotated by the grid orientation. This
# run has no latitude/longitude arrays, so the grid is taken as aligned with east
# (alpha = 0) and u_east = x_velocity, v_north = y_velocity exactly. prob.V_0 = -6 gives
# the wind a y component (wind_dir about 301 degrees), so a column taken from the wrong
# component, or a sign error in the direction, fails.
if(NOT WIN32 AND ERF_TEST_PYTHON)
  set(TEST_NAME StationSampling_EarthWinds)
  set(TEST_FILES_DIR ABL_MOST)
  setup_test()
  unset(TEST_FILES_DIR)
  resolve_test_exe("" "erf_exec" TEST_EXE)
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/ABL_MOST.i prob.V_0=-6.0 erf.station_names=W erf.station_sampling_interval=1 erf.W.field=x_velocity y_velocity u_east v_north wind_speed wind_dir erf.W.x=500 erf.W.y=500 erf.W.height_agl=8.0 100.0 > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_station_earth_winds.py ${CURRENT_TEST_BINARY_DIR}/Output_Stations/W.dat --alpha 0")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression;station" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
endif()

# A 3D variable the configuration cannot produce (#4488): qsnow under Kessler, which
# carries no ice. By default the run stops; with erf.station_allow_unavailable the
# column is kept, written as -999 and marked in the header, while a name that is no
# variable at all still stops the run. The kept case checks that column 3 (qsnow) is
# -999 on every row and column 2 (qv) is not.
if(NOT WIN32)
  set(_st_kessler_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/MoistBubble_Kessler_Restart)
  set(_st_kessler_opts "erf.station_names=S1 erf.station_sampling_interval=1 erf.S1.x=10000 erf.S1.y=200 erf.S1.height_agl=1000")
  add_test_abort(StationSampling_Unavailable3D_Aborts ${_st_kessler_dir}
                 MoistBubble_Kessler_Restart.i
                 "'qsnow' is a 3D plotfile variable but is not available in this configuration"
                 "${_st_kessler_opts} 'erf.S1.field=qv qsnow'")
  add_test_abort(StationSampling_Unavailable3D_MisspelledAborts ${_st_kessler_dir}
                 MoistBubble_Kessler_Restart.i
                 "'qsnoww' is neither a 3D plotfile variable nor a built-in 2D diagnostic"
                 "${_st_kessler_opts} erf.station_allow_unavailable=true 'erf.S1.field=qv qsnoww'")

  set(TEST_NAME StationSampling_Unavailable3D_AsMissing)
  set(TEST_FILES_DIR MoistBubble_Kessler_Restart)
  setup_test()
  unset(TEST_FILES_DIR)
  resolve_test_exe("" "erf_exec" TEST_EXE)
  set(_st_dat "${CURRENT_TEST_BINARY_DIR}/Output_Stations/S1.dat")
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/MoistBubble_Kessler_Restart.i max_step=3 erf.plot_int_1=-1 erf.check_int=-1 ${_st_kessler_opts} erf.station_allow_unavailable=true 'erf.S1.field=qv qsnow' > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && grep -q \"qsnow.*NOT AVAILABLE in this run\" ${_st_dat} && awk '!/^#/ { n++; if (\$3 != -999 || \$2 == -999) bad++ } END { exit !(n > 0 && bad == 0) }' ${_st_dat}")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression;station" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
endif()

# The same on a rotated grid: a 25 km Lambert-conformal wrfinput whose x axis
# turns by up to 11.4 degrees from east. Three stations (two placed by lat/long, one by x/y)
# must report the grid angle of the closed-form Lambert rotation, alpha = -n (lon - STAND_LON),
# to 0.01 degrees and rotate their winds by it, and the 2D sampled u_east/v_north must equal
# the 3D x/y winds rotated by that angle in every cell. On development the 2D fields were the
# unrotated grid winds (0.2 rad off). The wrfinput is not in the repository: the test is added
# when ${ERF_TEST_EXTRA_FILES_DIRECTORY}/EarthWinds_Lambert/wrfinput_d01 exists (see the case
# README).
set(_ew_wrf "${ERF_TEST_EXTRA_FILES_DIRECTORY}/EarthWinds_Lambert/wrfinput_d01")
if(ERF_ENABLE_NETCDF AND NOT WIN32 AND ERF_TEST_PYTHON AND EXISTS "${_ew_wrf}")
  set(TEST_NAME EarthWinds_Lambert)
  setup_test()
  file(COPY "${_ew_wrf}" DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
  resolve_test_exe("" "erf_exec" TEST_EXE)
  set(_ew_chk "${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_station_earth_winds.py")
  set(_ew_out "${CURRENT_TEST_BINARY_DIR}/Output_Stations")
  add_test(${TEST_NAME} sh -c
    "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/EarthWinds_Lambert.i > ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log 2>&1 && ${_ew_chk} ${_ew_out}/NW.dat --alpha 8.7845 --alpha-tol 0.01 --rtol 1e-6 && ${_ew_chk} ${_ew_out}/NE.dat --alpha -7.6411 --alpha-tol 0.01 --rtol 1e-6 && ${_ew_chk} ${_ew_out}/SW.dat --alpha 6.7324 --alpha-tol 0.01 --rtol 1e-6 && ${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_2d_earth_winds.py ${CURRENT_TEST_BINARY_DIR}/plt2d00001 ${CURRENT_TEST_BINARY_DIR}/plt00001 --k 10 --truelat1 30 --truelat2 60 --stand-lon -120")
  set_tests_properties(${TEST_NAME} PROPERTIES
      TIMEOUT 900 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
      LABELS "regression;station;netcdf" ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
  unset(TEST_NAME)
elseif(ERF_ENABLE_NETCDF)
  message(STATUS "Skipping EarthWinds_Lambert: ${_ew_wrf} not found")
endif()

# A small, generated three-level WRF case. The middle ERF patch starts six
# level-1 cells inside d02, so placing d03 relative to that patch shifts its
# global position. Check both the level-2 box and a coordinate-coded field,
# then restart with per-level wrflow files to re-read the nest box and forcing slices.
if(ERF_ENABLE_NETCDF AND ERF_TEST_PYTHON)
  execute_process(COMMAND "${ERF_TEST_PYTHON}" -c "import netCDF4, numpy"
                  RESULT_VARIABLE _wrf_nested_python_status
                  OUTPUT_QUIET ERROR_QUIET)
  if(_wrf_nested_python_status EQUAL 0)
    if(NOT WIN32)
      # A generated WRFInput whose physical mesh rises 2 m per column, with a small immersed
      # building and the two-stream ground shadow.  Under an overhead sun only the building
      # footprint is shaded.  Starting rays at the level-wide minimum ground instead of each
      # column's ground shades almost every uphill column.
      set(TEST_NAME WRFInput_IBSEBTerrain)
      set(TEST_FILES_DIR WRFInput_IBSEBTerrain)
      setup_test()
      file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_files/WRFInput_SEBSkinInit/make_wrfinput.py
        DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_run "${ERF_TEST_PYTHON} make_wrfinput.py --ibseb-terrain > generate.log && ${TEST_EXE} WRFInput_IBSEBTerrain.i amrex.call_addr2line=0 > ${_log} 2>&1")
      set(_check "${ERF_TEST_PYTHON} check_ibseb_terrain.py plt2d00000 plt00000 && grep -q 'from erf.buildings_file_name' ${_log}")
      add_test(${TEST_NAME} sh -c "rm -rf plt00000 plt2d00000 && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;ibseb;terrain;wrfinput"
        ATTACHED_FILES_ON_FAIL "${_log};${CURRENT_TEST_BINARY_DIR}/generate.log")
      unset(TEST_NAME)

      # The same physical mesh, with the text source removed from the inputs, exercises
      # the optional building_heights variable and its AGL-to-z_phys roof mapping.
      set(TEST_NAME WRFInput_IBBuildingsFromFile)
      set(TEST_FILES_DIR WRFInput_IBSEBTerrain)
      setup_test()
      file(READ "${CURRENT_TEST_BINARY_DIR}/WRFInput_IBSEBTerrain.i" _ib_wrf_deck)
      string(REPLACE "erf.buildings_file_name = \"building.txt\"\n" ""
        _ib_wrf_deck "${_ib_wrf_deck}")
      file(WRITE "${CURRENT_TEST_BINARY_DIR}/WRFInput_IBBuildingsFromFile.i" "${_ib_wrf_deck}")
      file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_files/WRFInput_SEBSkinInit/make_wrfinput.py
        DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_run "${ERF_TEST_PYTHON} make_wrfinput.py --ibseb-terrain > generate.log && ${TEST_EXE} WRFInput_IBBuildingsFromFile.i amrex.call_addr2line=0 > ${_log} 2>&1")
      set(_check "${ERF_TEST_PYTHON} check_ibseb_terrain.py plt2d00000 plt00000 && grep -q \"from this level's building_heights\" ${_log}")
      add_test(${TEST_NAME} sh -c "rm -rf plt00000 plt2d00000 && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS 1
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;ibseb;terrain;wrfinput"
        ATTACHED_FILES_ON_FAIL "${_log};${CURRENT_TEST_BINARY_DIR}/generate.log")
      unset(_ib_wrf_deck)
      unset(TEST_NAME)
      unset(TEST_FILES_DIR)
    endif()

    set(TEST_NAME WRFInput_CroppedParent)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
      "-DPYTHON=${ERF_TEST_PYTHON}"
      "-DTEST_DIR=${CURRENT_TEST_BINARY_DIR}"
      "-DRUN_DIR=${CURRENT_TEST_BINARY_DIR}"
      "-DERF_EXECUTABLE=${TEST_EXE}"
      "-DPLOTFILE_READER_DIR=${PROJECT_SOURCE_DIR}/Exec/Tools"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/RunWRFInputCroppedParent.cmake")
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS 1
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
      LABELS "regression;wrfinput"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/run.log;${CURRENT_TEST_BINARY_DIR}/run.err;${CURRENT_TEST_BINARY_DIR}/restart.log;${CURRENT_TEST_BINARY_DIR}/restart.err")
    unset(TEST_NAME)

    # Three generated levels whose nests start after the run, d02 2 s and d03 4 s after d01
    # (Tests/RunWRFInputDelayedNest.cmake, test_files/WRFInput_DelayedNest). Each level
    # appears on the step that reaches its start without erf.regrid_int, byte for byte as with
    # erf.regrid_int = 1 and across a restart from each of steps 2, 3 and 4; it appears on time
    # with steps of 0.2 s too, whose sum falls short of the start by round-off; a d03 that
    # starts with d02 appears with it; and a d03 inside d02's proper-nesting buffer stops the run.
    set(TEST_NAME WRFInput_DelayedNest)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
      "-DPYTHON=${ERF_TEST_PYTHON}"
      "-DTEST_DIR=${CURRENT_TEST_BINARY_DIR}"
      "-DRUN_DIR=${CURRENT_TEST_BINARY_DIR}"
      "-DERF_EXECUTABLE=${TEST_EXE}"
      "-DPLOTFILE_READER_DIR=${PROJECT_SOURCE_DIR}/Exec/Tools"
      "-DSLM_PARAMETER_FILE=${CMAKE_CURRENT_SOURCE_DIR}/test_files/SLM_AWAKEN/NoahmpTable.TBL"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/RunWRFInputDelayedNest.cmake")
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS 1
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
      LABELS "regression;wrfinput"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/noregrid/run.log;${CURRENT_TEST_BINARY_DIR}/regrid1/run.log;${CURRENT_TEST_BINARY_DIR}/restart/run.log;${CURRENT_TEST_BINARY_DIR}/restart2/run.log;${CURRENT_TEST_BINARY_DIR}/restart4/run.log;${CURRENT_TEST_BINARY_DIR}/same/run.log;${CURRENT_TEST_BINARY_DIR}/dt02/run.log;${CURRENT_TEST_BINARY_DIR}/edge/run.log;${CURRENT_TEST_BINARY_DIR}/edge/run.err")
    unset(TEST_NAME)

    # The two-stream force-restore balance on a wrfinput land mask with a shore, with a
    # level 1 that has no file of its own and takes its parent's mask. The fill of the new
    # level's surface fields reads that mask: a level 1 column over coarse water keeps the
    # parent's held values and no land column over water is counted, for a level made by a
    # regrid, for a level made at the start, and across a restart
    # (Tests/RunTwoStreamSEBLandMaskNewLevel.cmake,
    # test_files/TwoStream_SEBLandMaskNewLevel/check_new_level.py). With the fill run before
    # the mask reaches the level, the columns next to the shore take a land mean.
    set(TEST_NAME TwoStream_SEBLandMaskNewLevel)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
      "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
      "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
      "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
      "-DNRANKS=${NP}"
      "-DTEST_EXE=${TEST_EXE}"
      "-DCONFIG=$<CONFIG>"
      "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
      "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
      "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
      "-DGENERATOR=${CURRENT_TEST_BINARY_DIR}/make_wrfinput.py"
      "-DCHECKER=${CURRENT_TEST_BINARY_DIR}/check_new_level.py"
      "-DREADER_DIR=${PROJECT_SOURCE_DIR}/Exec/Tools"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/RunTwoStreamSEBLandMaskNewLevel.cmake")
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 600 PROCESSORS ${NP}
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
      LABELS "regression;radiation;wrfinput"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/regrid/simulation.log;${CURRENT_TEST_BINARY_DIR}/scratch/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/checker.log")
    unset(TEST_NAME)

    # The same files with level 2 refined only from k = 2 up (#4995): a WRF nest carries the
    # full eta column, so cell k of level 2 must hold layer k of d03, not layer k - 2. And with
    # level 1 cropped to start at i = 32, d03 (level-1 cells 26..31) does not fit inside it,
    # which must abort rather than be clipped by tagging.
    function(add_test_wrfinput_nest TEST_NAME RUNTIME_OPTIONS EXPECTED_MESSAGE CHECK_OPTIONS)
      set(TEST_FILES_DIR WRFInput_CroppedParent)
      setup_test()
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_run "${ERF_TEST_PYTHON} make_wrfinputs.py > generate.log && ${TEST_EXE} WRFInput_CroppedParent.i erf.check_int=-1 amrex.call_addr2line=0 ${RUNTIME_OPTIONS} > ${_log} 2>&1")
      if("${EXPECTED_MESSAGE}" STREQUAL "")
        add_test(${TEST_NAME} sh -c
            "( ${_run} || ( tail -n 40 ${_log} && false ) ) && ${ERF_TEST_PYTHON} check_result.py . ${PROJECT_SOURCE_DIR}/Exec/Tools --log ${TEST_NAME}.log ${CHECK_OPTIONS}")
      else()
        add_test(${TEST_NAME} sh -c "${_run}; cat ${_log}")
        set_tests_properties(${TEST_NAME} PROPERTIES PASS_REGULAR_EXPRESSION "${EXPECTED_MESSAGE}")
      endif()
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS 1
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_wrfinput_nest)
    add_test_wrfinput_nest(WRFInput_ShallowNest
        "amr.refine_whole_domain_dir=-1 amr.blocking_factor_z=2 amr.n_error_buf=0 erf.refinement_indicators=crop nest2 erf.nest2.max_level=2 erf.nest2.in_box_lo_indices=78 78 2 erf.nest2.in_box_hi_indices=95 95 7"
        "" "--klo 2")
    # An indicator that tests a field, with a box, covering both nest levels (#5036): its box
    #    is not registered as a nest, so the levels must still be d02 cropped by crop, and d03
    #    as its file gives it
    add_test_wrfinput_nest(WRFInput_FieldIndicatorAtNest
        "'erf.refinement_indicators=crop warm' erf.warm.field_name=theta erf.warm.value_greater=0 'erf.warm.in_box_lo=0 0 0' 'erf.warm.in_box_hi=20000 20000 800'"
        "" "")
    add_test_wrfinput_nest(WRFInput_Abort_NestOutsideParent
        "erf.crop.in_box_lo_indices=32 24 0"
        "The level-2 region of wrfinput_d03 does not fit inside the level-1 grids" "")
    # Two box indicators for the one file of level 1 stop the run (#5184); a real-space box meant
    #   for level 2, in a run that stops at level 1, is ignored there, since level 1 is the file's
    add_test_wrfinput_nest(WRFInput_Abort_MoreBoxesThanFiles
        "erf.refinement_indicators=crop crop2 erf.crop2.max_level=1 erf.crop2.in_box_lo_indices=24 24 0 erf.crop2.in_box_hi_indices=47 47 7"
        "Number of boxes doesn't match number of input files at level 1" "")
    add_test_wrfinput_nest(WRFInput_LoweredBoxIgnoredAtNest
        "amr.max_level=1 erf.refinement_indicators=crop deep erf.deep.max_level=2 erf.deep.in_box_lo=30000 30000 0 erf.deep.in_box_hi=36000 36000 800"
        "level 1 is read from nc_init_file_1 -- ignoring the box specified there" "")

    # Restart checkpoints from before the surface-temperature contract, holding SST and
    # TSK as potential temperature. The writing run's init type (job_info, or the explicit
    # legacy assertion) selects the pressure policy: level 0 WRFInput uses its first init
    # file, fine-level recovery is approximate after regridding, and Metgrid migration uses
    # restarted ground pressure or parent ground pressure for aloft-only coverage. Unknown
    # or unrecoverable provenance and invalid active values abort. A later fine-level init
    # file causes an abort only if it may have started and pressure provenance is ambiguous.
    # The fixture also checks land SST placeholders and version-2 direct restoration.
    set(TEST_NAME WRFInput_LegacySurfaceTemperature)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
      "-DPYTHON=${ERF_TEST_PYTHON}"
      "-DTEST_DIR=${CURRENT_TEST_BINARY_DIR}"
      "-DRUN_DIR=${CURRENT_TEST_BINARY_DIR}"
      "-DERF_EXECUTABLE=${TEST_EXE}"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/RunWRFInputLegacySurfaceTemperature.cmake")
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 600 PROCESSORS 1
      WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
      LABELS "regression;wrfinput"
      ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/run.log;${CURRENT_TEST_BINARY_DIR}/run.err")
    unset(TEST_NAME)

    # The land and soil fields of a wrfinput file with the two-stream force-restore balance and
    # no land model. make_wrfinput.py makes every field vary in both horizontal directions and
    # with the soil layer; check_log.py compares the component count, minimum and maximum the
    # reader reports with the file. The legs: every field present; some absent, which must be
    # skipped and not stop the run; the balance off, when no field may be asked for; an albedo
    # of 1.5, and flag values (SNOWH of -999 on every column, one SEAICE just below zero),
    # which must be reported and left out while the run goes on and the other fields are
    # held; a file with fewer atmospheric levels (3) than soil layers (4), which must still
    # give four layers; ZS and DZS left at zero, which is a file without them; ZS that starts
    # at zero, which is held; a restart, which must give every field back from the
    # checkpoint with the same count and range, also onto smaller boxes; and, with MPI, four
    # ranks on two boxes, so that two ranks hold no box, and the albedo of 1.5 on two ranks,
    # where the rank that holds it is not the one that prints. Two more runs have a second
    # level without a file of its own, refined by 2: made by tagging at the start, and made
    # by the regrid after step 1 and then moved and widened by the regrid after step 2. The
    # level must hold every field of level 0 each time, with the range of the level 0
    # columns under it, and the second regrid must take 64 of its 96 columns from level 0.
    function(add_test_wrfinput_surface_fields TEST_NAME MAKE_OPTIONS RUNTIME_OPTIONS CHECK_MODE RESTART_OPTIONS)
      # ARGV5: the number of ranks, or "" for a serial run. ARGV6: options of the first run
      # of a restart leg only; that run then has the balance off and is checked with "off".
      set(_launch "")
      set(_np 1)
      if(ARGC GREATER 5 AND NOT "${ARGV5}" STREQUAL "")
        set(_np ${ARGV5})
        set(_launch "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ARGV5} ${MPIEXEC_PREFLAGS} ")
      endif()
      set(_first_only "")
      set(_first_mode full)
      if(ARGC GREATER 6)
        set(_first_only "${ARGV6}")
        set(_first_mode off)
      endif()
      set(TEST_FILES_DIR WRFInput_SurfaceFields)
      setup_test()
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_make "${ERF_TEST_PYTHON} make_wrfinput.py ${MAKE_OPTIONS} > generate.log")
      set(_exe "${_launch}${TEST_EXE} WRFInput_SurfaceFields.i amrex.call_addr2line=0")
      if("${RESTART_OPTIONS}" STREQUAL "")
        set(_run "${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1")
      else()
        # The first run writes chk00000; the log that is checked is the restart's
        set(_first ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}_first.log)
        set(_run "rm -rf chk00000 && ${_exe} ${RUNTIME_OPTIONS} ${_first_only} erf.check_file=chk erf.check_int=1 > ${_first} 2>&1 && ${ERF_TEST_PYTHON} check_log.py ${_first_mode} ${_first} && ${_exe} ${RUNTIME_OPTIONS} erf.restart=chk00000 ${RESTART_OPTIONS} > ${_log} 2>&1")
      endif()
      set(_check "${ERF_TEST_PYTHON} check_log.py ${CHECK_MODE}")
      add_test(${TEST_NAME} sh -c
          "${_make} && ( ${_run} || ( tail -n 40 ${_log} && false ) ) && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${_np}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_wrfinput_surface_fields)
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields "" ""
        "full WRFInput_SurfaceFields.log" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Absent
        "--omit LAI SEAICE SNOWH SMOIS DZS" ""
        "partial WRFInput_SurfaceFields_Absent.log LAI SEAICE SNOWH SMOIS DZS" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_BalanceOff
        "" "erf.radiation.seb_prognostic_enable=false"
        "off WRFInput_SurfaceFields_BalanceOff.log" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Drop_Albedo
        "--bad ALBEDO 1.5" ""
        "drop WRFInput_SurfaceFields_Drop_Albedo.log ALBEDO=1" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Drop_FlagValues
        "--fill SNOWH -999 --bad SEAICE -0.001" ""
        "drop WRFInput_SurfaceFields_Drop_FlagValues.log SNOWH=96 SEAICE=1" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_ThinColumn
        "--nz 3" "amr.n_cell=12 8 3 geometry.prob_extent=12000.0 8000.0 300.0"
        "full WRFInput_SurfaceFields_ThinColumn.log" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_ZeroLayers
        "--zero-layers" ""
        "zero WRFInput_SurfaceFields_ZeroLayers.log" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_SurfaceZS
        "--surface-zs" ""
        "surfacezs WRFInput_SurfaceFields_SurfaceZS.log" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Restart
        "" ""
        "restart WRFInput_SurfaceFields_Restart.log" "max_step=0")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Restart_OtherGrids
        "" ""
        "restart WRFInput_SurfaceFields_Restart_OtherGrids.log --boxes 6" "amr.max_grid_size=4 erf.regrid_level_0_on_restart=true")
    # A restart without the balance still restores the fields, so they reach the next
    # checkpoint; a restart that turns the balance on from a checkpoint written without it
    # finds none and says so in a NOTE
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Restart_BalanceTurnedOff
        "" ""
        "restart WRFInput_SurfaceFields_Restart_BalanceTurnedOff.log --no-note" "erf.radiation.seb_prognostic_enable=false")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Restart_BalanceTurnedOn
        "" ""
        "nofields WRFInput_SurfaceFields_Restart_BalanceTurnedOn.log" "max_step=0" ""
        "erf.radiation.seb_prognostic_enable=false")
    set(_sfc_two_levels "amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.regrid_int=1 erf.v=1 erf.boxa.max_level=1 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0")
    set(_sfc_regrid "${_sfc_two_levels} max_step=3 erf.refinement_indicators=boxa boxb erf.boxa.start_time=0.5 erf.boxa.end_time=1.5 erf.boxb.max_level=1 erf.boxb.in_box_lo=4000.0 2000.0 erf.boxb.in_box_hi=10000.0 6000.0 erf.boxb.start_time=1.5")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_TaggedLevel
        "" "${_sfc_two_levels} erf.refinement_indicators=boxa"
        "tagged WRFInput_SurfaceFields_TaggedLevel.log" "")
    add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Regrid
        "" "${_sfc_regrid}"
        "regrid WRFInput_SurfaceFields_Regrid.log" "")
    if(ERF_ENABLE_MPI)
      add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Regrid_MPI
          "" "${_sfc_regrid} amr.max_grid_size=4"
          "regrid WRFInput_SurfaceFields_Regrid_MPI.log" "" 3)
      add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_MPI
          "" ""
          "full WRFInput_SurfaceFields_MPI.log" "" 4)
      add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Drop_Albedo_MPI
          "--bad ALBEDO 1.5" ""
          "drop WRFInput_SurfaceFields_Drop_Albedo_MPI.log ALBEDO=1" "" 2)
      add_test_wrfinput_surface_fields(WRFInput_SurfaceFields_Restart_MPI
          "" ""
          "restart WRFInput_SurfaceFields_Restart_MPI.log" "max_step=0" 3)
    endif()

    # The first skin temperature of the two-stream force-restore balance from the TSK of a
    # wrfinput file (erf.radiation.seb_init_skin_from_file). make_wrfinput.py writes
    # TSK = 280 + 0.5 i + 0.25 j and a block of water columns in both boxes; erf.rad_t_sfc is
    # 300 K. check_skin.py compares every column of the 2D plotfile with the formula: a land
    # column holds TSK, a water column 300 K. The legs: the input on, with a water TSK of
    # -999 K, which is not read; off, when every column holds 300 K as before; a file without
    # water and a second level without a file, made by tagging at the start, which must hold
    # the same linear field at its own column centers; a restart, which must not read the file
    # again; a nest with a file, with and without a lower boundary file of its own; a start
    # without a file, another radiation model, a land TSK of 350 K (above
    # seb_prognostic_t_max_k) and the balance not prognostic, each of which must stop the run
    # with a message that names the input; 350 K with the bound raised to 360 K, which runs;
    # and, with MPI, four ranks on two boxes, a land TSK of -999 K on each of two ranks, the
    # nest on small boxes and the restart.
    function(add_test_wrfinput_seb_skin TEST_NAME MAKE_OPTIONS RUNTIME_OPTIONS EXPECT CHECK)
      set(_launch "")
      set(_np 1)
      if(ARGC GREATER 5)
        set(_np ${ARGV5})
        set(_launch "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ARGV5} ${MPIEXEC_PREFLAGS} ")
      endif()
      set(TEST_FILES_DIR WRFInput_SEBSkinInit)
      setup_test()
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_make "${ERF_TEST_PYTHON} make_wrfinput.py ${MAKE_OPTIONS} > generate.log")
      set(_exe "${_launch}${TEST_EXE} WRFInput_SEBSkinInit.i amrex.call_addr2line=0")
      set(_py "${ERF_TEST_PYTHON} check_skin.py")
      if("${EXPECT}" STREQUAL "runs")
        set(_run "( ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      elseif("${EXPECT}" STREQUAL "stops")
        # The run must stop; CHECK then finds the message in the log
        set(_run "( ! ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 )")
      else()
        # A run of two steps with a checkpoint after the first, then a restart from it.
        # With "restart_deep_on" only the restart sets seb_init_t_deep_from_file: the
        # checkpoint is then one of a run without the input.
        set(_first ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}_first.log)
        set(_two "max_step=2 erf.check_file=chk erf.check_int=1")
        # With "restart_deep_off" only the first run sets it. With "restart_reservoir_off"
        # the first run has the deep reservoir (seb_deep_prognostic_enable) and the restart
        # has seb_init_t_deep_from_file in its place.
        set(_first_only "")
        set(_second "")
        if("${EXPECT}" STREQUAL "restart_deep_on")
          set(_second "erf.radiation.seb_init_t_deep_from_file=true")
        elseif("${EXPECT}" STREQUAL "restart_deep_off")
          set(_second "erf.radiation.seb_init_t_deep_from_file=false")
        elseif("${EXPECT}" STREQUAL "restart_other_q_deep")
          # The restart has another seb_q_deep_default: the deep moisture of the two runs
          # agrees only if the restart reads it from the checkpoint
          set(_second "erf.radiation.seb_q_deep_default=0.25")
        elseif("${EXPECT}" STREQUAL "restart_reservoir_off")
          set(_first_only "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.4")
          set(_second "erf.radiation.seb_init_t_deep_from_file=true")
        endif()
        set(_run "rm -rf chk0000? && ( ${_exe} ${RUNTIME_OPTIONS} ${_first_only} ${_two} erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} ${RUNTIME_OPTIONS} ${_second} ${_two} erf.restart=chk00001 erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      endif()
      string(REPLACE "@PY@" "${_py}" _check "${CHECK}")
      string(REPLACE "@LOG@" "${_log}" _check "${_check}")
      add_test(${TEST_NAME} sh -c "rm -rf plt2d* && ${_make} && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${_np}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_wrfinput_seb_skin)
    set(_skin_named "@PY@ log @LOG@ 'erf.radiation.seb_init_skin_from_file = true'")
    # The water column (8, 1) of the file holds -999 K here. The lower boundary file puts its
    # sea surface temperature there before the copy, so the unit test SEBSkinInit, not this
    # leg, is the test that the copy does not read a water value
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit "--water -999" "" runs
        "@PY@ file plt2d00000 --log @LOG@ --count 78 && @PY@ log @LOG@ 'The restoring temperature stays erf.radiation.seb_t_deep_default = 290 K in every column, up to 10 K from the values set'")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_Off "" "erf.radiation.seb_init_skin_from_file=false" runs
        "@PY@ default plt2d00000 --log @LOG@")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_TaggedLevel "--all-land"
        "amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.regrid_int=-1 erf.refinement_indicators=boxa erf.boxa.max_level=1 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0"
        runs "@PY@ tagged plt2d00000 --log @LOG@ --count 96 && @PY@ log @LOG@ 'ERF::init_seb_skin_from_file: level 1' --absent")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_Restart "" "" restart
        "@PY@ same plt2dA00002 plt2dB00002 --log @LOG@ && @PY@ log @LOG@ 'NOTE: erf.radiation.seb_init_skin_from_file is not used on a restart'")
    # The wrfinput reader itself needs TSK, so "no skin temperature" is a start without a file
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_NoFile "" "erf.init_type=Uniform" stops
        "${_skin_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no skin temperature'")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_NotTwoStream "" "erf.radiation_model=None" stops
        "${_skin_named} && @PY@ log @LOG@ 'needs erf.radiation_model = TwoStream' && test ! -e plt2d00000")
    # A second level with a wrfinput file of its own, and a lower boundary file of its own
    set(_skin_nest "amr.max_level=1 amr.ref_ratio_vect='2 2 1' erf.nc_init_file_1=wrfinput_d02")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_Nested "--nest"
        "${_skin_nest} erf.nc_low_file_1=wrflowinp_d02" runs
        "@PY@ nested plt2d00000 --log @LOG@ --count 78 --count 62")
    # ... and without one: the level's surface temperature follows its parent's
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_NestedParentLow "--nest" "${_skin_nest}" runs
        "@PY@ parentlow plt2d00000 --log @LOG@ --count 78 && @PY@ log @LOG@ 'level 1: the skin temperature is that of level 0, interpolated'")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_AboveRange "--land 350" "" stops
        "${_skin_named} && @PY@ log @LOG@ 'on 1 land column(s)' && @PY@ log @LOG@ '= [200.000000, 340.000000] K'")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_RangeRaised "--land 350"
        "erf.radiation.seb_prognostic_t_max_k=360" runs
        "@PY@ file plt2d00000 --land 350 --log @LOG@ --count 78")
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_NotPrognostic ""
        "erf.radiation.seb_prognostic_enable=false" stops
        "${_skin_named} && @PY@ log @LOG@ 'needs erf.radiation.seb_prognostic_enable = true'")
    # The range the balance holds the skin in: a reversed range stops the run with the
    # two inputs named
    add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_RangeReversed ""
        "erf.radiation.seb_prognostic_t_min_k=340 erf.radiation.seb_prognostic_t_max_k=200" stops
        "@PY@ log @LOG@ 'erf.radiation.seb_prognostic_t_min_k and seb_prognostic_t_max_k must satisfy 0 < t_min_k < t_max_k'")
    if(ERF_ENABLE_MPI)
      add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_MPI "" "" runs
          "@PY@ file plt2d00000 --log @LOG@ --count 78" 4)
      # One bad column in each box, so each rank holds one: the count is the sum over the ranks
      add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_FlagOnLand_MPI "--land -999 --land-west -999" "" stops
          "${_skin_named} && @PY@ log @LOG@ 'on 2 land column(s)'" 2)
      add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_Nested_MPI "--nest"
          "${_skin_nest} erf.nc_low_file_1=wrflowinp_d02 amr.max_grid_size=4" runs
          "@PY@ nested plt2d00000 --log @LOG@ --count 78 --count 62" 3)
      add_test_wrfinput_seb_skin(WRFInput_SEBSkinInit_Restart_MPI "" "" restart
          "@PY@ same plt2dA00002 plt2dB00002 --log @LOG@ && @PY@ log @LOG@ 'NOTE: erf.radiation.seb_init_skin_from_file is not used on a restart'" 3)
    endif()

    # The wrfbdy conversion against the initial state (issue #5149). make_wrf_hybrid.py
    # writes a wrfinput/wrfbdy pair on the hybrid coordinate (hybrid_opt = 2) over a hill,
    # with map factors up to 1.05, coupled the way real.exe couples it: PH with
    # c1f mu + c2f, U and V with (c1h mu + c2h)/msfuy and /msfvx. With
    # erf.check_wrfbdy_invariant ERF prints, for each side and field, the largest difference
    # between the decoupled and interpolated boundary data at the first time and the initial
    # state; check_invariant.py compares it with the tolerances. The legs: the pair as made;
    # without C1F/C2F in wrfinput, when the fallback c1f = 1, c2f = 0 must make u, v and the
    # density fail; the same on the sigma coordinate, where the fallback is exact; winds
    # coupled without the map factors, when u and v must fail; and, with MPI, four ranks.
    function(add_test_wrfbdy_hybrid TEST_NAME MAKE_OPTIONS CHECK_OPTIONS)
      set(_launch "")
      set(_np 1)
      if(ARGC GREATER 3)
        set(_np ${ARGV3})
        set(_launch "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ARGV3} ${MPIEXEC_PREFLAGS} ")
      endif()
      set(TEST_FILES_DIR WRFBdy_HybridInvariant)
      setup_test()
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_make "${ERF_TEST_PYTHON} make_wrf_hybrid.py ${MAKE_OPTIONS} > generate.log")
      set(_exe "${_launch}${TEST_EXE} WRFBdy_HybridInvariant.i amrex.call_addr2line=0")
      set(_run "( ${_exe} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      set(_check "${ERF_TEST_PYTHON} check_invariant.py ${_log} ${CHECK_OPTIONS}")
      if(ERF_PRECISION STREQUAL "SINGLE")
        set(_check "${_check} --single")
      endif()
      add_test(${TEST_NAME} sh -c "${_make} && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${_np}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput;wrfbdy" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_wrfbdy_hybrid)
    # The first leg also requires boundary points outside the WRF column (#5562), where the
    #   boundary remap must apply the initial state's end policy
    add_test_wrfbdy_hybrid(WRFBdy_HybridInvariant "" "--outside")
    add_test_wrfbdy_hybrid(WRFBdy_HybridInvariant_NoCF "--no-cf"
        "--fail u --fail v --fail rho --log 'wrfinput has no C1F/C2F'")
    add_test_wrfbdy_hybrid(WRFBdy_HybridInvariant_Sigma_NoCF "--hybrid0 --no-cf"
        "--log 'wrfinput has no C1F/C2F'")
    add_test_wrfbdy_hybrid(WRFBdy_HybridInvariant_NoMapFac "--bdy-without-msf" "--fail u --fail v")
    if(ERF_ENABLE_MPI)
      add_test_wrfbdy_hybrid(WRFBdy_HybridInvariant_MPI "" "" 4)
    endif()

    # The deep (restoring) temperature of the same balance from the TMN of the wrfinput file
    # (erf.radiation.seb_init_t_deep_from_file), on the same deck. make_wrfinput.py writes
    # TMN = 275 + 0.25 i + 0.5 j; erf.radiation.seb_t_deep_default is 290 K. check_skin.py
    # --field deep compares every column of seb_t_deep with the formula: a land column holds
    # TMN, a water column 290 K. The deck leaves the input off and the legs set it on the
    # command line, which is read after the deck. The legs: the input on, two steps, with a water TMN of 350 K, which is not read, and the deep
    # temperature still the file's after the two steps; off, when every column holds 290 K
    # after two steps as before; on with the skin input off; a second level without a file,
    # made by tagging; a nest with a file, with and without a lower boundary file of its own
    # (TMN is the nest's own in both); a restart, whose deep and skin temperatures must be
    # those of the run without a restart, bit for bit; a restart with the input from a
    # checkpoint of a run without it, which keeps 290 K and says so; the input with the deep
    # reservoir (seb_deep_prognostic_enable), at the start, after two steps (within 0.01 K
    # of TMN and not equal to it) and through a restart, where the deep moisture comes back
    # too; a checkpoint of the reservoir restarted with the input in its place; a second
    # level made by a regrid after the start; a restart without the input from a
    # checkpoint that holds the field, which goes back to 290 K and says so; a restart of
    # the nest, where the coarse columns under the nest hold the mean of the nest's land
    # TMN after the first step; a land TMN of 150 K, below seb_prognostic_t_min_k; a file
    # without TMN, a start without a file, a water TMN of -999 K (the reader then does not
    # hold the field), a land TMN of 350 K, another radiation model and the balance not
    # prognostic, each of which must stop the run with a message that names the input; 350 K
    # with the bound raised to 360 K, which runs; and, with MPI, four ranks on two boxes, a
    # land TMN of 350 K on each of two ranks, the nest on small boxes and the restart.
    set(_deep_on "erf.radiation.seb_init_t_deep_from_file=true")
    set(_deep_named "@PY@ log @LOG@ 'erf.radiation.seb_init_t_deep_from_file = true'")
    set(_deep_restart "@PY@ same plt2dA00002 plt2dB00002 --field deep && @PY@ file plt2dB00002 --field deep && @PY@ same plt2dA00002 plt2dB00002 && @PY@ log @LOG@ 'ERF::init_seb_t_deep_from_file' --absent && @PY@ log @LOG@ 'NOTE: erf.radiation.seb_init_t_deep_from_file is not used on a restart'")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit "--tmn-water 350" "${_deep_on} max_step=2" runs
        "@PY@ file plt2d00000 --field deep --log @LOG@ --count 78 && @PY@ file plt2d00002 --field deep && @PY@ file plt2d00000 --log @LOG@ --count 78 && @PY@ log @LOG@ 'water columns keep erf.radiation.seb_t_deep_default = 290 K. The balance does not evolve it.' && @PY@ log @LOG@ 'The restoring temperature stays' --absent")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_Off "" "max_step=2" runs
        "@PY@ default plt2d00000 --field deep && @PY@ default plt2d00002 --field deep && @PY@ log @LOG@ 'ERF::init_seb_t_deep_from_file' --absent")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_SkinOff ""
        "${_deep_on} erf.radiation.seb_init_skin_from_file=false" runs
        "@PY@ file plt2d00000 --field deep --log @LOG@ --count 78 && @PY@ default plt2d00000")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_TaggedLevel "--all-land"
        "${_deep_on} amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.regrid_int=-1 erf.refinement_indicators=boxa erf.boxa.max_level=1 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0"
        runs "@PY@ tagged plt2d00000 --field deep --log @LOG@ --count 96 && @PY@ log @LOG@ 'ERF::init_seb_t_deep_from_file: level 1' --absent")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_Nested "--nest"
        "${_deep_on} ${_skin_nest} erf.nc_low_file_1=wrflowinp_d02" runs
        "@PY@ nested plt2d00000 --field deep --log @LOG@ --count 78 --count 62")
    # Without a lower boundary file of its own the nest's skin follows its parent's; its TMN
    # is still its own file's
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_NestedParentLow "--nest" "${_deep_on} ${_skin_nest}" runs
        "@PY@ nested plt2d00000 --field deep --log @LOG@ --count 78 --count 62 && @PY@ log @LOG@ 'level 1: the skin temperature is that of level 0, interpolated'")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_Restart "" "${_deep_on}" restart "${_deep_restart}")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_OlderCheckpoint "" "" restart_deep_on
        "@PY@ default plt2dB00002 --field deep && @PY@ same plt2dA00002 plt2dB00002 && @PY@ log @LOG@ 'NOTE: the checkpoint has no TwoStream_TDeep: erf.radiation.seb_init_t_deep_from_file is not used on this restart' && @PY@ log @LOG@ 'ERF::init_seb_t_deep_from_file' --absent")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_DeepPrognostic ""
        "${_deep_on} erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.4 max_step=2" runs
        "@PY@ file plt2d00000 --field deep --log @LOG@ --count 78 && @PY@ near plt2d00002 --field deep --tol 0.01 && @PY@ log @LOG@ 'It is the first value of the deep reservoir, which evolves.'")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_DeepPrognostic_Restart ""
        "${_deep_on} erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.4" restart_other_q_deep
        "@PY@ same plt2dA00002 plt2dB00002 --field deep && @PY@ near plt2dB00002 --field deep --tol 0.01 && @PY@ same plt2dA00002 plt2dB00002 && @PY@ same plt2dA00002 plt2dB00002 --field qdeep && @PY@ log @LOG@ 'ERF::init_seb_t_deep_from_file' --absent")
    # A checkpoint of a run with the deep reservoir, restarted with the deep input in its
    # place: the deep temperature of the checkpoint is read and stays as it is, and the log
    # says that the deep moisture of the checkpoint is not read
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_ReservoirCheckpoint "" "" restart_reservoir_off
        "@PY@ same plt2dA00001 plt2dB00002 --field deep && @PY@ log @LOG@ 'NOTE: the checkpoint holds TwoStream_QDeep, which is not read' && @PY@ log @LOG@ 'NOTE: the deep temperature of the checkpoint is read and does not evolve in this run' && @PY@ log @LOG@ 'NOTE: erf.radiation.seb_init_t_deep_from_file is not used on a restart' && @PY@ log @LOG@ 'ERF::init_seb_t_deep_from_file' --absent")
    # A second level made by a regrid after the start: its deep temperature is its parent's
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_RegridLevel "--all-land"
        "${_deep_on} max_step=2 amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.regrid_int=1 erf.refinement_indicators=boxa erf.boxa.max_level=1 erf.boxa.start_time=0.5 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0"
        runs "@PY@ file plt2d00000 --all-land --field deep --levels 1 --log @LOG@ --count 96 && @PY@ tagged plt2d00002 --field deep")
    # The input on in the first run only: the restart goes back to the default
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_RestartInputOff "" "${_deep_on}" restart_deep_off
        "@PY@ file plt2dA00002 --field deep && @PY@ default plt2dB00002 --field deep && @PY@ log @LOG@ 'NOTE: the checkpoint holds TwoStream_TDeep, which is not read'")
    # The nest through a restart: both levels come back, and the level 0 columns under the
    # nest hold the mean of the nest's land TMN (two-way coupling) from the first step on
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_Nested_Restart "--nest"
        "${_deep_on} ${_skin_nest} erf.nc_low_file_1=wrflowinp_d02" restart
        "@PY@ same plt2dA00002 plt2dB00002 --field deep && @PY@ nested plt2dB00002 --field deep --averaged && @PY@ same plt2dA00002 plt2dB00002 && @PY@ log @LOG@ 'ERF::init_seb_t_deep_from_file' --absent")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_NoTMN "--no-tmn" "${_deep_on}" stops
        "${_deep_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no usable TMN'")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_NoFile ""
        "${_deep_on} erf.radiation.seb_init_skin_from_file=false erf.init_type=Uniform" stops
        "${_deep_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no usable TMN'")
    # The reader does not hold a field with a value outside its own range, on water too
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_FlagOnWater "--tmn-water -999" "${_deep_on}" stops
        "${_deep_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no usable TMN'")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_NotTwoStream "" "${_deep_on} erf.radiation.seb_init_skin_from_file=false erf.radiation_model=None" stops
        "${_deep_named} && @PY@ log @LOG@ 'needs erf.radiation_model = TwoStream' && test ! -e plt2d00000")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_AboveRange "--tmn-land 350" "${_deep_on}" stops
        "${_deep_named} && @PY@ log @LOG@ 'on 1 land column(s)' && @PY@ log @LOG@ '= [200.000000, 340.000000] K'")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_BelowRange "--tmn-land 150" "${_deep_on}" stops
        "${_deep_named} && @PY@ log @LOG@ 'on 1 land column(s)' && @PY@ log @LOG@ '= [200.000000, 340.000000] K'")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_RangeRaised "--tmn-land 350"
        "${_deep_on} erf.radiation.seb_prognostic_t_max_k=360" runs
        "@PY@ file plt2d00000 --field deep --land 350 --log @LOG@ --count 78")
    add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_NotPrognostic ""
        "${_deep_on} erf.radiation.seb_init_skin_from_file=false erf.radiation.seb_prognostic_enable=false" stops
        "${_deep_named} && @PY@ log @LOG@ 'needs erf.radiation.seb_prognostic_enable = true'")
    if(ERF_ENABLE_MPI)
      add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_MPI "" "${_deep_on} max_step=2" runs
          "@PY@ file plt2d00000 --field deep --log @LOG@ --count 78 && @PY@ file plt2d00002 --field deep" 4)
      # One bad column in each box, so each rank holds one: the count is the sum over the ranks
      add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_AboveRange_MPI "--tmn-land 350 --tmn-land-west 350" "${_deep_on}" stops
          "${_deep_named} && @PY@ log @LOG@ 'on 2 land column(s)'" 2)
      add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_Nested_MPI "--nest"
          "${_deep_on} ${_skin_nest} erf.nc_low_file_1=wrflowinp_d02 amr.max_grid_size=4" runs
          "@PY@ nested plt2d00000 --field deep --log @LOG@ --count 78 --count 62" 3)
      add_test_wrfinput_seb_skin(WRFInput_SEBDeepInit_Restart_MPI "" "${_deep_on}" restart "${_deep_restart}" 3)
    endif()

    # The first soil water of the two-stream force-restore balance from the wrfinput file's
    # soil moisture, with erf.radiation.seb_init_soil_moisture_from_file.
    # Tests/test_files/WRFInput_SEBSoilInit/make_wrfinput.py writes four soil layers 0.125,
    # 0.25, 0.625 and 1 m thick with SMOIS = 0.0625 + 0.015625 n^2 + 0.00390625 i + 0.0078125 j
    # and a block of water columns in both boxes; the deck's defaults are 0.75 and 0.875,
    # values SMOIS never takes. check_soil.py works out the layer means over the two depths
    # of the balance on its own and compares seb_q_sfc and seb_q_deep of every column with
    # them: bit for bit at the start, and after two steps against the restore of q_s toward
    # q_deep, which is the whole update without a latent heat flux. The legs: the input on,
    # off, other depths (a depth inside a layer, the whole soil), thicknesses that are not exact in single precision, a
    # tagged level without a file, a nest with a file, the restart cases (same input, input
    # only in the restart, input only in the first run), the deep reservoir, and the stops:
    # soil shallower than the depth, a mean above the upper bound, below the lower bound or
    # above the porosity, a file without SMOIS or DZS, a water value the reader refuses, no
    # file, another radiation model, the balance not prognostic and the two checks of
    # seb_deep_layer_depth_m; with MPI, four ranks on two boxes, a refused column on each of
    # two ranks, the nest on small boxes and the restart.
    function(add_test_wrfinput_seb_soil TEST_NAME MAKE_OPTIONS RUNTIME_OPTIONS EXPECT CHECK)
      set(_launch "")
      set(_np 1)
      if(ARGC GREATER 5)
        set(_np ${ARGV5})
        set(_launch "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ARGV5} ${MPIEXEC_PREFLAGS} ")
      endif()
      set(TEST_FILES_DIR WRFInput_SEBSoilInit)
      setup_test()
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_make "${ERF_TEST_PYTHON} make_wrfinput.py ${MAKE_OPTIONS} > generate.log")
      set(_exe "${_launch}${TEST_EXE} WRFInput_SEBSoilInit.i amrex.call_addr2line=0")
      set(_py "${ERF_TEST_PYTHON} check_soil.py")
      if("${EXPECT}" STREQUAL "runs")
        set(_run "( ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      elseif("${EXPECT}" STREQUAL "stops")
        # The run must stop; CHECK then finds the message in the log
        set(_run "( ! ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 )")
      else()
        # A run of two steps with a checkpoint after the first, then a restart from it.
        # "restart_on": only the restart has the input. "restart_off": only the first run.
        # "restart_reservoir": both have the input, only the restart the deep reservoir.
        set(_first ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}_first.log)
        set(_two "max_step=2 erf.check_file=chk erf.check_int=1")
        set(_in "erf.radiation.seb_init_soil_moisture_from_file")
        set(_a "")
        set(_b "")
        if("${EXPECT}" STREQUAL "restart_reservoir")
          # Only the restart has the deep reservoir (and the porosity it needs)
          set(_b "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.5")
        elseif("${EXPECT}" STREQUAL "restart_on")
          set(_a "${_in}=false")
        elseif("${EXPECT}" STREQUAL "restart_off")
          set(_b "${_in}=false")
        endif()
        set(_run "rm -rf chk0000? && ( ${_exe} ${RUNTIME_OPTIONS} ${_a} ${_two} erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} ${RUNTIME_OPTIONS} ${_b} ${_two} erf.restart=chk00001 erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      endif()
      string(REPLACE "@PY@" "${_py}" _check "${CHECK}")
      string(REPLACE "@LOG@" "${_log}" _check "${_check}")
      add_test(${TEST_NAME} sh -c "rm -rf plt2d* && ${_make} && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${_np}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_wrfinput_seb_soil)
    set(_soil_named "@PY@ log @LOG@ 'erf.radiation.seb_init_soil_moisture_from_file = true'")
    set(_soil_report "ERF::init_seb_soil_moisture_from_file")
    # A water column of the file holds SMOIS = 1 here; a water value is not used
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit "--water 1" "max_step=2" runs
        "@PY@ file plt2d00000 --log @LOG@ --count 78 && @PY@ file plt2d00002 --steps 2 && @PY@ log @LOG@ 'q_deep holds its value in each column; q_s relaxes toward it.'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Off "" "erf.radiation.seb_init_soil_moisture_from_file=false" runs
        "@PY@ default plt2d00000 && @PY@ log @LOG@ '${_soil_report}' --absent")
    # 0.25 m ends at the bottom of the second layer and 0.5 m inside the third
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Depths ""
        "erf.radiation.seb_moisture_layer_depth_m=0.25 erf.radiation.seb_deep_layer_depth_m=0.5" runs
        "@PY@ file plt2d00000 --d1 0.25 --d2 0.5 --log @LOG@ --count 78")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_WholeSoil "" "erf.radiation.seb_deep_layer_depth_m=2.0" runs
        "@PY@ file plt2d00000 --d2 2.0 --log @LOG@ --count 78")
    # Thicknesses that single precision does not hold exactly
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_InexactLayers "--dzs 0.1 0.3 0.6 1.0" "" runs
        "@PY@ file plt2d00000 --dzs 0.1 0.3 0.6 1.0 --tol 1.0e-6 --log @LOG@ --count 78")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_TaggedLevel "--all-land"
        "amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.regrid_int=-1 erf.refinement_indicators=boxa erf.boxa.max_level=1 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0"
        runs "@PY@ tagged plt2d00000 --log @LOG@ --count 96 && @PY@ log @LOG@ '${_soil_report}: level 1' --absent")
    set(_soil_nest "amr.max_level=1 amr.ref_ratio_vect='2 2 1' erf.nc_init_file_1=wrfinput_d02 erf.nc_low_file_1=wrflowinp_d02")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Nested "--nest" "${_soil_nest}" runs
        "@PY@ nested plt2d00000 --log @LOG@ --count 78 --count 62")
    set(_soil_restart "@PY@ same plt2dA00002 plt2dB00002 && @PY@ file plt2dB00002 --steps 2 && @PY@ log @LOG@ 'NOTE: erf.radiation.seb_init_soil_moisture_from_file is not used on a restart' && @PY@ log @LOG@ '${_soil_report}' --absent")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Restart "" "" restart "${_soil_restart}")
    # Both levels come back from the checkpoint
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Nested_Restart "--nest" "${_soil_nest}" restart
        "@PY@ same plt2dA00002 plt2dB00002 && @PY@ nested plt2dB00002 --averaged && @PY@ log @LOG@ '${_soil_report}' --absent")
    # With two-way coupling a level 0 column under the nest holds the mean of the q_deep of its fine land columns
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Nested_AveragedDown "--nest" "${_soil_nest} max_step=2" runs
        "@PY@ nested plt2d00002 --averaged")
    # A regrid after the first step re-makes the tagged level: q_deep is kept through it
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_TaggedLevel_Regrid "--all-land"
        "max_step=2 amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.regrid_int=1 erf.refinement_indicators=boxa erf.boxa.max_level=1 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0"
        runs "@PY@ tagged plt2d00002 --deep-only")
    # The input with the deep temperature from the file too, and no reservoir
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Restart_WithTDeep "--tmn" "erf.radiation.seb_init_t_deep_from_file=true" restart "${_soil_restart}")
    # A restart that adds the deep reservoir: its deep moisture is the checkpoint's, per column
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_RestartAddsReservoir ""
        "erf.radiation.seb_q_sfc_default=0.4375 erf.radiation.seb_q_deep_default=0.46875" restart_reservoir
        "@PY@ file plt2dB00002 --defaults 0.4375 0.46875 --steps 2 && @PY@ log @LOG@ 'NOTE: the checkpoint has no TwoStream_TDeep; erf.radiation.seb_t_deep_default starts the deep temperature and the deep moisture is the checkpoint' && @PY@ log @LOG@ 'seb_q_deep_default start the deep reservoir' --absent")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_OlderCheckpoint "" "" restart_on
        "@PY@ same plt2dA00002 plt2dB00002 && @PY@ default plt2dB00002 --deep-only && @PY@ log @LOG@ 'NOTE: the checkpoint has no TwoStream_QDeep: erf.radiation.seb_init_soil_moisture_from_file is not used on this restart' && @PY@ log @LOG@ '${_soil_report}' --absent")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_RestartInputOff "" "" restart_off
        "@PY@ file plt2dA00002 --steps 2 && @PY@ default plt2dB00002 --deep-only && @PY@ log @LOG@ 'NOTE: the checkpoint holds TwoStream_QDeep, which is not read'")
    # The deep reservoir: without rain or evaporation it holds its first value, the file's
    set(_soil_reservoir "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.5 erf.radiation.seb_q_sfc_default=0.4375 erf.radiation.seb_q_deep_default=0.46875")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Reservoir "" "${_soil_reservoir} max_step=2" runs
        "@PY@ file plt2d00000 --defaults 0.4375 0.46875 --log @LOG@ --count 78 && @PY@ file plt2d00002 --defaults 0.4375 0.46875 --steps 2 && @PY@ log @LOG@ 'q_deep is the first value of the deep reservoir.'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Reservoir_Restart "" "${_soil_reservoir}" restart
        "@PY@ same plt2dA00002 plt2dB00002 && @PY@ file plt2dB00002 --defaults 0.4375 0.46875 --steps 2 && @PY@ log @LOG@ '${_soil_report}' --absent")
    # A top layer saturated at the porosity: the file's single-precision 0.439 is 2.4e-8 of
    # the value above the double, and the column starts on the porosity
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_AtPorosity "--land 0 0.439"
        "erf.radiation.seb_deep_prognostic_enable=true erf.radiation.seb_soil_porosity=0.439 erf.radiation.seb_q_sfc_default=0.375 erf.radiation.seb_q_deep_default=0.375" runs
        "@PY@ file plt2d00000 --land 0 0.439 --defaults 0.375 0.375 --tol 1.0e-7 --log @LOG@ --count 78")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_AbovePorosity "--land 0 0.625" "${_soil_reservoir}" stops
        "${_soil_named} && @PY@ log @LOG@ 'min(erf.radiation.seb_prognostic_q_max, the porosity)] = [0.000000, 0.500000] m3/m3 on 1 land column(s) over the top 0.100000 m and on 0 over the top 1.000000 m; the largest such mean is 0.625000 m3/m3. The porosity (erf.radiation.seb_soil_porosity, or MAXSMC of erf.radiation.seb_soil_type) is one value for the domain'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_TooShallow "" "erf.radiation.seb_deep_layer_depth_m=2.5" stops
        "${_soil_named} && @PY@ log @LOG@ '2.000000 m in all) must each be finite and > 0 and together reach erf.radiation.seb_deep_layer_depth_m = 2.500000 m'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_AboveRange "--land 0 0.5" "erf.radiation.seb_prognostic_q_max=0.25" stops
        "${_soil_named} && @PY@ log @LOG@ 'erf.radiation.seb_prognostic_q_max] = [0.000000, 0.250000] m3/m3 on 1 land column(s) over the top 0.100000 m and on 0 over the top 1.000000 m; the largest such mean is 0.500000 m3/m3' && @PY@ log @LOG@ 'is one value for the domain' --absent")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_RangeRaised "--land 0 0.5" "" runs
        "@PY@ file plt2d00000 --land 0 0.5 --log @LOG@ --count 78")
    # The top layer holds less than 0.09375 in 18 land columns (i + 2 j < 8); the lowest mean
    # of the top meter is 0.10546875
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_BelowRange "" "erf.radiation.seb_prognostic_q_min=0.09375" stops
        "${_soil_named} && @PY@ log @LOG@ '[0.093750, 1.000000] m3/m3 on 18 land column(s) over the top 0.100000 m and on 0 over the top 1.000000 m' && @PY@ log @LOG@ 'the largest such mean' --absent")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_NoSMOIS "--omit SMOIS" "" stops
        "${_soil_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no usable SMOIS'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_NoDZS "--omit DZS" "" stops
        "${_soil_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no usable DZS'")
    # The reader does not hold a field with a value outside its own range, on water too
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_FlagOnWater "--water -999" "" stops
        "${_soil_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no usable SMOIS'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_NoFile "" "erf.init_type=Uniform" stops
        "${_soil_named} && @PY@ log @LOG@ 'the initial file of level 0 gave no usable SMOIS'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_NotTwoStream "" "erf.radiation_model=None" stops
        "${_soil_named} && @PY@ log @LOG@ 'needs erf.radiation_model = TwoStream'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_NotPrognostic "" "erf.radiation.seb_prognostic_enable=false" stops
        "${_soil_named} && @PY@ log @LOG@ 'needs erf.radiation.seb_prognostic_enable = true'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_DepthNotUsed ""
        "erf.radiation.seb_init_soil_moisture_from_file=false erf.radiation.seb_deep_layer_depth_m=0.5" stops
        "@PY@ log @LOG@ 'erf.radiation.seb_deep_layer_depth_m is used only with erf.radiation.seb_deep_prognostic_enable = true or erf.radiation.seb_init_soil_moisture_from_file = true'")
    add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_DepthNotDeeper "" "erf.radiation.seb_deep_layer_depth_m=0.1" stops
        "@PY@ log @LOG@ 'erf.radiation.seb_deep_layer_depth_m must be deeper than seb_moisture_layer_depth_m'")
    if(ERF_ENABLE_MPI)
      add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_MPI "" "max_step=2" runs
          "@PY@ file plt2d00000 --log @LOG@ --count 78 && @PY@ file plt2d00002 --steps 2" 4)
      # One refused column in each box, so each rank holds one: the count is the sum over the ranks
      # and the largest refused mean, 0.5 in the second box, is the largest over the ranks
      add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_AboveRange_MPI "--land 0 0.5 --land-west 0 0.375"
          "erf.radiation.seb_prognostic_q_max=0.25" stops
          "${_soil_named} && @PY@ log @LOG@ 'on 2 land column(s) over the top 0.100000 m' && @PY@ log @LOG@ 'the largest such mean is 0.500000 m3/m3' && @PY@ log @LOG@ 'the largest such mean is 0.375000 m3/m3' --absent" 2)
      add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Nested_AveragedDown_MPI "--nest" "${_soil_nest} max_step=2 amr.max_grid_size=4" runs
          "@PY@ nested plt2d00002 --averaged" 3)
      add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Nested_MPI "--nest" "${_soil_nest} amr.max_grid_size=4" runs
          "@PY@ nested plt2d00000 --log @LOG@ --count 78 --count 62" 3)
      add_test_wrfinput_seb_soil(WRFInput_SEBSoilInit_Restart_MPI "" "" restart "${_soil_restart}" 3)
    endif()

    # The ground's albedo and emissivity per column from the wrfinput file, with
    # erf.radiation.seb_albedo_from_file and erf.radiation.seb_emissivity_from_file.
    # Tests/test_files/WRFInput_SEBSurfaceMaps/make_wrfinput.py writes
    # ALBBCK = 0.125 + 0.03125 i + 0.015625 j, ALBEDO = ALBBCK + 0.0625 and
    # EMISS = 0.875 + 0.0078125 i - 0.00390625 j, with a block of water columns in both
    # boxes; the deck's inputs are 0.75 and 0.5, values the file never takes. check_maps.py
    # compares seb_albedo and seb_emissivity of every column with the formulas, at the start
    # and after a step, and the absorbed fluxes with the closed forms: over the land columns,
    # which share the sky and the first skin temperature, seb_sw_net / (1 - albedo) and
    # seb_lw_net / emissivity are each one value. The legs: both inputs on; off, when every
    # column holds the deck's inputs as before; each input alone; a file without ALBBCK,
    # which gives ALBEDO; a uniform file against a run with the same two values as inputs,
    # bit for bit after two steps; a tagged level without a file, also made and moved by
    # regrids, with boxes that span the column and with boxes that do not; a nest with a
    # file; a restart; the balance on its default fluxes; the snow layer, whose albedo is blended onto
    # the file's; and the stops: no ALBBCK and no ALBEDO, a
    # value outside [0, 1], no EMISS, no EMISS in the nest's file or in the checkpoint of
    # a restart, no ALBBCK with the snow layer, a diffuse albedo, no
    # file, another radiation model and the balance not prognostic; with MPI, four ranks on
    # two boxes, the nest and the regrid on small boxes and the restart.
    function(add_test_wrfinput_seb_maps TEST_NAME MAKE_OPTIONS RUNTIME_OPTIONS EXPECT CHECK)
      set(_launch "")
      set(_np 1)
      if(ARGC GREATER 5)
        set(_np ${ARGV5})
        set(_launch "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ARGV5} ${MPIEXEC_PREFLAGS} ")
      endif()
      set(TEST_FILES_DIR WRFInput_SEBSurfaceMaps)
      setup_test()
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_first ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}_first.log)
      set(_make "${ERF_TEST_PYTHON} make_wrfinput.py ${MAKE_OPTIONS} > generate.log")
      set(_exe "${_launch}${TEST_EXE} WRFInput_SEBSurfaceMaps.i amrex.call_addr2line=0")
      set(_py "${ERF_TEST_PYTHON} check_maps.py")
      if("${EXPECT}" STREQUAL "runs")
        set(_run "( ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      elseif("${EXPECT}" STREQUAL "stops")
        # The run must stop; CHECK then finds the message in the log
        set(_run "( ! ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 )")
      elseif("${EXPECT}" STREQUAL "restart")
        # A run of two steps with a checkpoint after the first, then a restart from it
        set(_two "max_step=2 erf.check_file=chk erf.check_int=1")
        set(_run "rm -rf chk0000? && ( ${_exe} ${RUNTIME_OPTIONS} ${_two} erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} ${RUNTIME_OPTIONS} ${_two} erf.restart=chk00001 erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      elseif("${EXPECT}" STREQUAL "restart_stops")
        # A run with RUNTIME_OPTIONS writes a checkpoint; the restart from it, with the
        # deck as it is, must stop
        set(_run "rm -rf chk0000? && ( ${_exe} ${RUNTIME_OPTIONS} erf.check_file=chk erf.check_int=1 > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ! ${_exe} erf.restart=chk00001 > ${_log} 2>&1 )")
      else()
        # "pair": two runs of two steps on the same file. The first takes the file's fields;
        # the second holds RUNTIME_OPTIONS, the same values as inputs, and no map.
        set(_off "erf.radiation.seb_albedo_from_file=false erf.radiation.seb_emissivity_from_file=false")
        set(_run "( ${_exe} max_step=2 erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} max_step=2 ${_off} ${RUNTIME_OPTIONS} erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      endif()
      string(REPLACE "@PY@" "${_py}" _check "${CHECK}")
      string(REPLACE "@LOG@" "${_log}" _check "${_check}")
      add_test(${TEST_NAME} sh -c "rm -rf plt2d* && ${_make} && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${_np}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_wrfinput_seb_maps)
    set(_maps_alb "erf.radiation.seb_albedo_from_file")
    set(_maps_eps "erf.radiation.seb_emissivity_from_file")
    # At the start, after the step, and the absorbed fluxes of the step
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps "" "" runs
        "@PY@ file plt2d00000 --log @LOG@ --count 96 && @PY@ file plt2d00001 && @PY@ fluxes plt2d00001")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Off "" "${_maps_alb}=false ${_maps_eps}=false" runs
        "@PY@ file plt2d00000 --albedo input --emissivity input --log @LOG@ && @PY@ file plt2d00001 --albedo input --emissivity input")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_AlbedoOnly "--no-emiss" "${_maps_eps}=false" runs
        "@PY@ file plt2d00000 --emissivity input --log @LOG@ --count 96 && @PY@ file plt2d00001 --emissivity input")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_EmissivityOnly "--no-albbck --no-albedo" "${_maps_alb}=false" runs
        "@PY@ file plt2d00000 --albedo input --log @LOG@ --count 96 && @PY@ file plt2d00001 --albedo input")
    # A file without the snow-free albedo: the albedo of the file's time
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_NoALBBCK "--no-albbck" "" runs
        "@PY@ file plt2d00000 --albedo ALBEDO --log @LOG@ --count 96 && @PY@ file plt2d00001 --albedo ALBEDO")
    # The map reaches the sweep and the balance as the input does: a uniform file against
    # the same two values as inputs
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_UniformAsInputs "--uniform"
        "erf.radiation.surface_albedo_sw=0.25 erf.radiation.surface_emissivity_lw=0.9375" pair
        "@PY@ same plt2dA00002 plt2dB00002 --uniform")
    set(_maps_two_levels "amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.boxa.max_level=1 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_TaggedLevel ""
        "${_maps_two_levels} erf.regrid_int=-1 erf.refinement_indicators=boxa" runs
        "@PY@ tagged plt2d00000 --log @LOG@ --count 96 --count 64 && @PY@ tagged plt2d00001 && @PY@ log @LOG@ 'of the level below'")
    # The level is made by a regrid after the first step and moved by one after the second
    set(_maps_regrid "${_maps_two_levels} max_step=3 erf.regrid_int=1 erf.refinement_indicators=boxa boxb erf.boxa.start_time=0.5 erf.boxa.end_time=1.5 erf.boxb.max_level=1 erf.boxb.in_box_lo=4000.0 2000.0 erf.boxb.in_box_hi=10000.0 6000.0 erf.boxb.start_time=1.5")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Regrid "" "${_maps_regrid}" runs
        "@PY@ file plt2d00000 --log @LOG@ --count 96 && @PY@ tagged plt2d00002 && @PY@ tagged plt2d00003")
    # The same two regrids for a level whose boxes do not span the column: it never sweeps
    # and takes its radiation from level 0, so only the copy after the regrid sets its fields
    set(_maps_partial "${_maps_two_levels} max_step=3 erf.regrid_int=1 erf.refinement_indicators=boxa boxb erf.boxa.in_box_lo=2000.0 2000.0 0.0 erf.boxa.in_box_hi=6000.0 6000.0 300.0 erf.boxa.start_time=0.5 erf.boxa.end_time=1.5 erf.boxb.max_level=1 erf.boxb.in_box_lo=4000.0 2000.0 0.0 erf.boxb.in_box_hi=10000.0 6000.0 300.0 erf.boxb.start_time=1.5")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_PartialDepthRegrid "" "${_maps_partial}" runs
        "@PY@ file plt2d00000 --log @LOG@ --count 96 && @PY@ tagged plt2d00002 && @PY@ tagged plt2d00003")
    set(_maps_nest "amr.max_level=1 amr.ref_ratio_vect='2 2 1' erf.nc_init_file_1=wrfinput_d02 erf.nc_low_file_1=wrflowinp_d02")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Nested "--nest" "${_maps_nest}" runs
        "@PY@ nested plt2d00000 --log @LOG@ --count 96 --count 64 && @PY@ nested plt2d00001")
    # The nest's file holds ALBEDO and no ALBBCK under a parent with ALBBCK: the run goes
    # on with the file's values and the log warns that the two levels hold different kinds
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Nested_MixedAlbedo "--nest --nest-albedo-only" "${_maps_nest}" runs
        "@PY@ nested plt2d00000 --count 96 --count 64 --nest-albedo ALBEDO --log @LOG@ && @PY@ log @LOG@ 'WARNING: ${_maps_alb} = true: level 1 takes ALBEDO and level 0 takes ALBBCK' && @PY@ log ${CMAKE_CURRENT_BINARY_DIR}/test_files/WRFInput_SEBSurfaceMaps_Nested/WRFInput_SEBSurfaceMaps_Nested.log 'WARNING: ${_maps_alb}' --absent")
    set_tests_properties(WRFInput_SEBSurfaceMaps_Nested_MixedAlbedo PROPERTIES DEPENDS WRFInput_SEBSurfaceMaps_Nested)
    # The nest's file has no EMISS: level 1 does not fall back on level 0
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Nested_NoEMISS "--nest --nest-no-emiss" "${_maps_nest}" stops
        "@PY@ log @LOG@ '${_maps_eps} = true: the initial file gave level 1 no usable EMISS'")
    set(_maps_restart "@PY@ same plt2dA00002 plt2dB00002 && @PY@ file plt2dB00002 --log @LOG@ --count 96 && @PY@ log @LOG@ 'takes the ALBBCK of the checkpoint' && @PY@ log @LOG@ 'takes the EMISS of the checkpoint'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Restart "" "" restart "${_maps_restart}")
    # The input set for the first time on a restart, from a checkpoint without the field
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Restart_NoEMISS "--no-emiss" "${_maps_eps}=false" restart_stops
        "@PY@ log @LOG@ '${_maps_eps} = true: the checkpoint holds for level 0 no usable EMISS'")
    # Without seb_use_radiation_fluxes the fields still come from the file; the log says
    # that they act on the sweep and not on the balance
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_FluxDefaults "" "erf.radiation.seb_use_radiation_fluxes=false" runs
        "@PY@ file plt2d00000 --log @LOG@ --count 96 && @PY@ file plt2d00001 && @PY@ log @LOG@ 'NOTE: erf.radiation.seb_use_radiation_fluxes = false: the balance takes its net shortwave and longwave from'")
    # One ALBBCK outside [0, 1] with ALBEDO in the file: the reader drops ALBBCK and the
    # albedo is ALBEDO
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_ALBBCKOutside "--bad ALBBCK 1.5" "" runs
        "@PY@ file plt2d00000 --albedo ALBEDO --log @LOG@ --count 96 && @PY@ file plt2d00001 --albedo ALBEDO")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_NoAlbedo "--no-albbck --no-albedo" "" stops
        "@PY@ log @LOG@ '${_maps_alb} = true: the initial file gave level 0 no usable ALBBCK or ALBEDO'")
    # One value outside [0, 1]: the reader does not keep the field
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_AlbedoOutside "--bad ALBBCK 1.5 --no-albedo" "" stops
        "@PY@ log @LOG@ '${_maps_alb} = true: the initial file gave level 0 no usable ALBBCK or ALBEDO'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_EmissivityOutside "--bad EMISS -0.5" "" stops
        "@PY@ log @LOG@ '${_maps_eps} = true: the initial file gave level 0 no usable EMISS'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_NoEMISS "--no-emiss" "" stops
        "@PY@ log @LOG@ '${_maps_eps} = true: the initial file gave level 0 no usable EMISS (a wrfinput file written by real.exe holds none; a wrfout file does)'")
    # The snow layer blends its albedo onto the file's snow-free albedo of each land column:
    # with 30 kg/m^2 of snow and a critical 10 kg/m^2 the covered fraction is 0.75 in the
    # first sweep. The fields at the start are the file's. A file without ALBBCK must stop:
    # ALBEDO may already hold the snow of the file's time.
    set(_maps_snow "erf.radiation.seb_snow_enable=true erf.radiation.seb_precipitation_source=microphysics erf.moisture_model=Kessler erf.radiation.seb_soil_porosity=0.45 erf.radiation.seb_snow_initial_swe_kg_m2=30.0 erf.radiation.seb_snow_albedo=0.7 erf.radiation.seb_snow_critical_swe_kg_m2=10.0")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Snow "" "${_maps_snow}" runs
        "@PY@ file plt2d00000 --log @LOG@ --count 96 && @PY@ file plt2d00001 --snow 30.0")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Snow_NoALBBCK "--no-albbck" "${_maps_snow}" stops
        "@PY@ log @LOG@ 'erf.radiation.seb_snow_enable = true: the initial file gave level 0 no usable ALBBCK, the snow-free albedo the snow albedo is blended onto'")
    # The sun's height acts on a snow-free albedo too. The deck's surface_albedo_sw = 0.75 is
    # above the 1/2.14 = 0.467 that seb_albedo_sun_angle allows, a stop at start-up that would
    # come first, so the test lowers it.
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_SunAngle_NoALBBCK "--no-albbck" "erf.radiation.seb_albedo_sun_angle=true erf.radiation.surface_albedo_sw=0.4" stops
        "@PY@ log @LOG@ 'erf.radiation.seb_albedo_sun_angle = true: the initial file gave level 0 no usable ALBBCK'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_DiffuseAlbedo "" "erf.radiation.surface_albedo_sw_diffuse=0.2" stops
        "@PY@ log @LOG@ 'erf.radiation.surface_albedo_sw_diffuse cannot be given with ${_maps_alb} = true'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_NoFile "" "erf.init_type=Uniform" stops
        "@PY@ log @LOG@ '${_maps_alb} = true: the initial file gave level 0 no usable ALBBCK or ALBEDO'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_NotTwoStream "" "erf.radiation_model=None" stops
        "@PY@ log @LOG@ '${_maps_alb} = true needs erf.radiation_model = TwoStream'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_NotPrognostic "" "erf.radiation.seb_prognostic_enable=false" stops
        "@PY@ log @LOG@ '${_maps_alb} = true needs erf.radiation.seb_prognostic_enable = true'")
    add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_EmissivityNotPrognostic "" "${_maps_alb}=false erf.radiation.seb_prognostic_enable=false" stops
        "@PY@ log @LOG@ '${_maps_eps} = true needs erf.radiation.seb_prognostic_enable = true'")
    add_test(NAME WRFInput_SEBSurfaceMaps_LayoutChecker COMMAND ${ERF_TEST_PYTHON}
             ${CMAKE_CURRENT_SOURCE_DIR}/test_files/WRFInput_SEBSurfaceMaps/check_maps.py layout-self-test)
    set_tests_properties(WRFInput_SEBSurfaceMaps_LayoutChecker PROPERTIES LABELS "regression;wrfinput")
    if(ERF_ENABLE_MPI)
      add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_MPI "" "" runs
          "@PY@ file plt2d00000 --log @LOG@ --count 96 && @PY@ file plt2d00001 && @PY@ fluxes plt2d00001" 4)
      add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Nested_MPI "--nest" "${_maps_nest} amr.max_grid_size=4" runs
          "@PY@ nested plt2d00000 --log @LOG@ --count 96 --count 64 && @PY@ nested plt2d00001" 3)
      # A contiguous WRFInput nest that max_grid_size does not chop must still be
      # chopped until every rank has a box (#5698); the exact-footprint path used
      # to leave it one box. erf.v prints the BoxArray.
      add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Nested_RankAware_MPI "--nest" "${_maps_nest} erf.v=1" runs
          "@PY@ nested plt2d00000 --min-boxes 3 --log @LOG@ --count 96 --count 64 && @PY@ layout @LOG@ 1 3" 3)
      add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Nested_RankAware4_MPI "--nest" "${_maps_nest} erf.v=1" runs
          "@PY@ nested plt2d00000 --min-boxes 4 --log @LOG@ --count 96 --count 64 && @PY@ layout @LOG@ 1 4" 4)
      add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Regrid_MPI "" "${_maps_regrid} amr.max_grid_size=4" runs
          "@PY@ file plt2d00000 --log @LOG@ --count 96 && @PY@ tagged plt2d00002 && @PY@ tagged plt2d00003" 3)
      add_test_wrfinput_seb_maps(WRFInput_SEBSurfaceMaps_Restart_MPI "" "" restart "${_maps_restart}" 3)
    endif()

    # The soil and land-use categories per column from the wrfinput file, with
    # erf.radiation.seb_soil_type_from_file and erf.radiation.seb_vegetation_type_from_file.
    # Tests/test_files/WRFInput_SEBTypeMaps/make_wrfinput.py writes a different ISLTYP and
    # IVGTYP in neighboring land columns, every STAS category but water (14) and every
    # MODIS category, with a block of water columns in both boxes; the deck's categories
    # are 6 and 10. check_types.py recomputes the six moisture fields of every column from
    # Noah-MP's tables at the column's own water content, skin and shortwave, and checks
    # the start-up report against the file's categories. The legs: both inputs on; off,
    # when every column holds the deck's categories as before; each input alone; a file of
    # the deck's categories against a run without the inputs, bit for bit after two steps;
    # a tagged level and a regrid, whose columns take the categories of the level below; a
    # nest with its own file; a restart; and the stops: no moisture coupling, no
    # seb_soil_type or seb_vegetation_type, water soil or an unknown category on a land
    # column, a file of USGS land uses, another init_type, a land-surface model and
    # another radiation model; with MPI, four ranks on two boxes, the nest and the restart.
    function(add_test_wrfinput_seb_types TEST_NAME MAKE_OPTIONS RUNTIME_OPTIONS EXPECT CHECK)
      set(_launch "")
      set(_np 1)
      if(ARGC GREATER 5)
        set(_np ${ARGV5})
        set(_launch "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ARGV5} ${MPIEXEC_PREFLAGS} ")
      endif()
      set(TEST_FILES_DIR WRFInput_SEBTypeMaps)
      setup_test()
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_first ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}_first.log)
      set(_make "${ERF_TEST_PYTHON} make_wrfinput.py ${MAKE_OPTIONS} > generate.log")
      set(_exe "${_launch}${TEST_EXE} WRFInput_SEBTypeMaps.i amrex.call_addr2line=0")
      set(_py "${ERF_TEST_PYTHON} check_types.py")
      if("${EXPECT}" STREQUAL "runs")
        set(_run "( ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      elseif("${EXPECT}" STREQUAL "stops")
        set(_run "( ! ${_exe} ${RUNTIME_OPTIONS} > ${_log} 2>&1 )")
      elseif("${EXPECT}" STREQUAL "restart_switch")
        # A run of two steps without RUNTIME_OPTIONS, with a checkpoint after the first, then
        # a restart from it with them
        set(_two "max_step=2 erf.check_file=chk erf.check_int=1")
        set(_run "rm -rf chk0000? && ( ${_exe} ${_two} erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} ${RUNTIME_OPTIONS} ${_two} erf.restart=chk00001 erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      elseif("${EXPECT}" STREQUAL "restart")
        # A run of two steps with a checkpoint after the first, then a restart from it
        set(_two "max_step=2 erf.check_file=chk erf.check_int=1")
        set(_run "rm -rf chk0000? && ( ${_exe} ${RUNTIME_OPTIONS} ${_two} erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} ${RUNTIME_OPTIONS} ${_two} erf.restart=chk00001 erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      elseif("${EXPECT}" STREQUAL "versus")
        # Two runs of three steps on the same file: the first with RUNTIME_OPTIONS, the
        # second with SEB_VERSUS_OPTIONS (set by the caller); each writes plt2dA/B and pltA/B
        set(_two "max_step=3 erf.plot_int_1=1 erf.plot_vars_1=x_velocity y_velocity z_velocity theta erf.plot2d_vars_1=z0 u_star t_star Olen")
        set(_run "rm -rf plt0* pltA* pltB* && ( ${_exe} ${RUNTIME_OPTIONS} ${_two} erf.plot_file_1=pltA erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} ${SEB_VERSUS_OPTIONS} ${_two} erf.plot_file_1=pltB erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      else()
        # "pair": two runs of two steps on the same file. The first takes the file's
        # categories; the second holds RUNTIME_OPTIONS and neither input.
        set(_off "erf.radiation.seb_soil_type_from_file=false erf.radiation.seb_vegetation_type_from_file=false")
        set(_run "( ${_exe} max_step=2 erf.plot2d_file_1=plt2dA > ${_first} 2>&1 || ( tail -n 40 ${_first} && false ) ) && ( ${_exe} max_step=2 ${_off} ${RUNTIME_OPTIONS} erf.plot2d_file_1=plt2dB > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) )")
      endif()
      string(REPLACE "@PY@" "${_py}" _check "${CHECK}")
      string(REPLACE "@LOG@" "${_log}" _check "${_check}")
      add_test(${TEST_NAME} sh -c "rm -rf plt2d* && ${_make} && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${_np}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_wrfinput_seb_types)
    set(_types_soil "erf.radiation.seb_soil_type_from_file")
    set(_types_veg "erf.radiation.seb_vegetation_type_from_file")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps "" "" runs
        "@PY@ file plt2d00000 --log @LOG@ && @PY@ file plt2d00001 --params-only")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Off "" "${_types_soil}=false ${_types_veg}=false" runs
        "@PY@ file plt2d00000 --soil input --veg input --log @LOG@ && @PY@ file plt2d00001 --soil input --veg input --params-only")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_SoilOnly "" "${_types_veg}=false" runs
        "@PY@ file plt2d00000 --veg input --log @LOG@")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_VegetationOnly "" "${_types_soil}=false" runs
        "@PY@ file plt2d00000 --soil input --log @LOG@")
    # A file of the deck's categories leaves the run as it is without the inputs
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_UniformAsInputs "--uniform" "" pair
        "@PY@ same plt2dA00002 plt2dB00002 --uniform")
    set(_types_two_levels "amr.max_level=1 amr.ref_ratio_vect=2 2 1 amr.n_error_buf=0 amr.blocking_factor=2 erf.boxa.max_level=1 erf.boxa.in_box_lo=2000.0 2000.0 erf.boxa.in_box_hi=6000.0 6000.0")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_TaggedLevel ""
        "${_types_two_levels} erf.regrid_int=-1 erf.refinement_indicators=boxa" runs
        "@PY@ file plt2d00000 --level1 tagged --log @LOG@")
    # The level is made by a regrid after the first step and moved by one after the second
    set(_types_regrid "${_types_two_levels} max_step=3 erf.regrid_int=1 erf.refinement_indicators=boxa boxb erf.boxa.start_time=0.5 erf.boxa.end_time=1.5 erf.boxb.max_level=1 erf.boxb.in_box_lo=4000.0 2000.0 erf.boxb.in_box_hi=10000.0 6000.0 erf.boxb.start_time=1.5")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Regrid "" "${_types_regrid}" runs
        "@PY@ file plt2d00000 --log @LOG@ && @PY@ file plt2d00002 --params-only --level1 tagged && @PY@ file plt2d00003 --params-only --level1 tagged")
    set(_types_nest "amr.max_level=1 amr.ref_ratio_vect='2 2 1' erf.nc_init_file_1=wrfinput_d02 erf.nc_low_file_1=wrflowinp_d02")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Nested "--nest" "${_types_nest}" runs
        "@PY@ file plt2d00000 --level1 nested --log @LOG@ && @PY@ file plt2d00001 --params-only --level1 nested")
    set(_types_restart "@PY@ same plt2dA00002 plt2dB00002 && @PY@ file plt2dB00002 --params-only --log @LOG@ && @PY@ log @LOG@ 'take the soil category of the checkpoint'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Restart "" "" restart "${_types_restart}")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_NoMoisture "" "erf.radiation.seb_surface_layer_uses_moisture=false" stops
        "@PY@ log @LOG@ '${_types_soil} = true needs erf.radiation.seb_surface_layer_uses_moisture = true'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_NoSoilType "" "${_types_veg}=false erf.radiation.seb_vegetation_type=0 erf.radiation.seb_soil_type=0" stops
        "@PY@ log @LOG@ '${_types_soil} = true needs erf.radiation.seb_soil_type'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_NoVegetationType "" "erf.radiation.seb_vegetation_type=0" stops
        "@PY@ log @LOG@ '${_types_veg} = true needs erf.radiation.seb_vegetation_type'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_WaterSoilOnLand "--land-soil 14" "" stops
        "@PY@ log @LOG@ '${_types_soil} = true: level 0 has land columns (land mask >= 1) whose soil category from the initial file is not a Noah-MP STAS category' && @PY@ log @LOG@ 'category: columns 14: 1'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_UnknownSoil "--land-soil 0" "${_types_veg}=false" stops
        "@PY@ log @LOG@ '1 column(s) outside 1-19'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_UnknownLandUse "--land-veg 21" "${_types_soil}=false" stops
        "@PY@ log @LOG@ '${_types_veg} = true: level 0 has 1 land column(s) (land mask >= 1) whose land-use category from the initial file is not a Noah-MP MODIS category (1-20)'")
    # The domain category must have vegetation: urban (13) and barren tundra (20) have LAI 0
    # all year in Noah-MP's table, like 15-17
    foreach(_bare 13 20)
        add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_BareDomainVegetation${_bare} "" "${_types_veg}=false erf.radiation.seb_vegetation_type=${_bare}" stops
            "@PY@ log @LOG@ 'erf.radiation.seb_vegetation_type = ${_bare}' && @PY@ log @LOG@ 'has no vegetation in Noah-MP'")
    endforeach()
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_USGS "--mminlu USGS" "" stops
        "@PY@ log @LOG@ 'numbers its land uses in the categories of MMINLU = \"USGS\"'")
    # Without MMINLU the categories are taken as MODIS ones
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_NoMMINLU "--mminlu ''" "" runs
        "@PY@ file plt2d00000 --log @LOG@")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_LandSurfaceModel "" "erf.land_surface_model=SLM" stops
        "@PY@ log @LOG@ '${_types_soil} = true cannot be used with a land-surface'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_NotTwoStream "" "erf.radiation_model=None" stops
        "@PY@ log @LOG@ '${_types_soil} = true needs erf.radiation_model = TwoStream'")
    # The land roughness per column, with erf.most.roughness_type_land = vegetation_table:
    # check_types.py roughness recomputes the z0 of every land column from Noah-MP's Z0MVT,
    # Z0SOIL and the deck's seb_vegetation_fraction, and with a constant sea roughness
    # (erf.most.roughness_type_sea = constant) the z0 of every water column, erf.most.z0,
    # here the one value of the deck's soil and vegetation, 0.75 * 0.12 + 0.25 * 0.002 =
    # 0.0905 m. The legs: on; off, when every column holds that one value as before; a
    # tagged level, a regrid and a nest; a restart, and a restart that turns it on; and the
    # stops.
    set(_rough_z0 "0.0905")
    set(_rough_sea "erf.most.roughness_type_land=vegetation_table erf.most.roughness_type_sea=constant")
    set(_rough "${_rough_sea} erf.most.z0=${_rough_z0}")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Roughness "" "${_rough}" runs
        "@PY@ roughness plt2d00000 --water ${_rough_z0} && @PY@ roughness plt2d00001 --water ${_rough_z0} && @PY@ log @LOG@ 'take the roughness of their land-use category (Noah-MP Z0MVT and Z0SOIL, seb_vegetation_fraction = 0.75): 0.002 m to 1 m'")
    # Without vegetation_table: one value in every column, the constant sea roughness too
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessOff "" "erf.most.roughness_type_sea=constant" runs
        "@PY@ roughness plt2d00001 --z0 ${_rough_z0} --water ${_rough_z0} && @PY@ log @LOG@ 'init_seb_roughness_map' --absent")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessTaggedLevel ""
        "${_rough} ${_types_two_levels} erf.regrid_int=-1 erf.refinement_indicators=boxa" runs
        "@PY@ roughness plt2d00000 --level1 tagged --water ${_rough_z0}")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessRegrid "" "${_rough} ${_types_regrid}" runs
        "@PY@ roughness plt2d00002 --level1 tagged --water ${_rough_z0} && @PY@ roughness plt2d00003 --level1 tagged --water ${_rough_z0}")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessNested "--nest" "${_rough} ${_types_nest}" runs
        "@PY@ roughness plt2d00000 --level1 nested --water ${_rough_z0} && @PY@ roughness plt2d00001 --level1 nested --water ${_rough_z0}")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessRestart "" "${_rough}" restart
        "@PY@ roughness plt2dA00002 --water ${_rough_z0} && @PY@ roughness plt2dB00002 --water ${_rough_z0}")
    # A checkpoint of one land roughness, restarted with vegetation_table: the map replaces
    # it over land (the water columns keep the checkpoint's Charnock roughness)
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessRestartOn "" "${_rough}" restart_switch
        "@PY@ roughness plt2dB00002 && @PY@ roughness plt2dA00002 --z0 ${_rough_z0}")
    # A domain all of urban land (13, no vegetation: z0 = Z0MVT = 1 m exactly) on two
    # levels, made by a regrid after the first step and moved by one after the second: the
    # map must give the run of erf.most.z0 = 1, bit for bit, from the first fluxes (the
    # plotfiles of step 0) and in the ghost columns of the fine level at the coarse/fine
    # boundary (the velocities of step 3, the first step on the moved level)
    set(SEB_VERSUS_OPTIONS "erf.most.z0=1.0 ${_types_regrid}")
    set(_rough_vs "--fields z0,u_star,t_star,Olen")
    set(_rough_vs3 "--fields x_velocity,y_velocity,z_velocity,theta")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessUniform "--all-land 13"
        "erf.most.roughness_type_land=vegetation_table ${_types_regrid}" versus
        "@PY@ same plt2dA00000 plt2dB00000 ${_rough_vs} && @PY@ same plt2dA00003 plt2dB00003 ${_rough_vs} && @PY@ same pltA00003 pltB00003 ${_rough_vs3}")
    set(_rough_key "erf.most.roughness_type_land = vegetation_table")
    # erf.most.z0 with vegetation_table is the roughness of the water columns of a
    # constant sea roughness: the land columns keep the map, on both levels after regrids
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessWaterZ0 "" "${_rough_sea} erf.most.z0=0.0002 ${_types_regrid}" runs
        "@PY@ roughness plt2d00002 --level1 tagged --water 0.0002 && @PY@ roughness plt2d00003 --level1 tagged --water 0.0002")
    # With any other sea roughness erf.most.z0 would act nowhere: the run stops
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessWithZ0 "" "erf.most.roughness_type_land=vegetation_table erf.most.z0=0.1" stops
        "@PY@ log @LOG@ '${_rough_key} cannot be used with erf.most.z0 unless erf.most.roughness_type_sea = constant'")
    # ... and with a constant sea roughness it must be given, not taken from the land
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessSeaNoZ0 "" "${_rough_sea}" stops
        "@PY@ log @LOG@ '${_rough_key} with erf.most.roughness_type_sea = constant needs erf.most.z0'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessWithFile "" "${_rough} erf.most.roughness_file_name=z0.txt" stops
        "@PY@ log @LOG@ '${_rough_key} cannot be used with erf.most.roughness_file_name'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessNoTypes "" "${_rough} ${_types_veg}=false" stops
        "@PY@ log @LOG@ '${_rough_key} needs erf.radiation_model = TwoStream and ${_types_veg} = true'")
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessUnknown "" "erf.most.roughness_type_land=forest" stops
        "@PY@ log @LOG@ 'Undefined MOST roughness type for land: forest (constant or vegetation_table)'")
    # Prescribed surface fluxes use no roughness over land: the run stops before the file
    # (most.sfc_file) is read
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessSfcFluxes "" "${_rough} erf.most.use_sfc_fluxes=true" stops
        "@PY@ log @LOG@ '${_rough_key} cannot be used with erf.most.use_sfc_fluxes'")
    # The one roughness of seb_vegetation_type = 1 (0.75 * 1.09 + 0.25 * 0.002 = 0.818 m)
    # lies above erf.most.zref = 0.5 m, the map's grassland (0.0905 m) below it: the run must
    # not stop on the one value, which no column keeps
    add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessBelowZref "--all-land 10"
        "erf.most.roughness_type_land=vegetation_table erf.radiation.seb_vegetation_type=1 erf.most.zref=0.5" runs
        "@PY@ roughness plt2d00000 --z0 0.0905 --water 0.0905 && @PY@ roughness plt2d00001 --z0 0.0905 --water 0.0905 && @PY@ log @LOG@ 'take erf.most.roughness_type_land = vegetation_table) is 0.818 m'")
    if(ERF_ENABLE_MPI)
      add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_MPI "" "" runs
          "@PY@ file plt2d00000 --log @LOG@ && @PY@ file plt2d00001 --params-only" 4)
      add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Nested_MPI "--nest" "${_types_nest} amr.max_grid_size=4" runs
          "@PY@ file plt2d00000 --level1 nested --log @LOG@" 3)
      add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Restart_MPI "" "" restart "${_types_restart}" 3)
      # Four ranks on boxes of 4 cells, split in z too (duplicate planar boxes)
      add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_Roughness_MPI "" "${_rough} amr.max_grid_size=4" runs
          "@PY@ roughness plt2d00000 --water ${_rough_z0} && @PY@ roughness plt2d00001 --water ${_rough_z0}" 4)
      add_test_wrfinput_seb_types(WRFInput_SEBTypeMaps_RoughnessRegrid_MPI "" "${_rough} ${_types_regrid} amr.max_grid_size=4" runs
          "@PY@ roughness plt2d00002 --level1 tagged --water ${_rough_z0} && @PY@ roughness plt2d00003 --level1 tagged --water ${_rough_z0}" 3)
    endif()

    # Two disjoint sibling WRF nests on AMR level 1 with WRFInput initialization,
    # terrain-fitted coordinates, and Noah-MP land-surface model: verifies cold start
    # (terrain_reconstruction = exact and average), multi-box/multi-rank per-nest NetCDF
    # land & restart I/O, restart parity (fcompare + Noah-MP checkpoint comparison),
    # and fail-closed abort when a sibling nest restart file is missing.
    if(ERF_ENABLE_NOAHMP)
      set(TEST_NAME WRF_SiblingNests_NoahMP)
      setup_test()
      resolve_test_exe("" "erf_exec" TEST_EXE)
      add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLAND_DIR=${PROJECT_SOURCE_DIR}/Exec/RegTests/NoahMP_Ideal"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DGENERATOR=${CURRENT_TEST_BINARY_DIR}/make_wrfinputs.py"
        "-DCHECKER=${CURRENT_TEST_BINARY_DIR}/check_sibling_nests.py"
        "-DREADER_DIR=${PROJECT_SOURCE_DIR}/Exec/Tools"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/RunWRFSiblingNestsNoahMP.cmake")
      set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
        LABELS "regression;wrfinput;noahmp"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/cold/simulation.log;${CURRENT_TEST_BINARY_DIR}/cold/checker.log;${CURRENT_TEST_BINARY_DIR}/restart/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart/fcompare.log;${CURRENT_TEST_BINARY_DIR}/restart/checker.log;${CURRENT_TEST_BINARY_DIR}/restart_reordered/simulation.log;${CURRENT_TEST_BINARY_DIR}/restart_reordered/checker.log;${CURRENT_TEST_BINARY_DIR}/restart_4ranks/simulation.log;${CURRENT_TEST_BINARY_DIR}/avg_faces/simulation.log;${CURRENT_TEST_BINARY_DIR}/partial_chk/simulation.log;${CURRENT_TEST_BINARY_DIR}/missing_all_lev1/simulation.log;${CURRENT_TEST_BINARY_DIR}/legacy_no_manifest/simulation.log")
      unset(TEST_NAME)

      # Multilevel WRF nesting + Noah-MP edge cases: touching/overlapping rejection,
      # 3-level vertical refinement (2->2, 2->1, 1->2, 1->1, cropped, bad nz),
      # multi-parent GRID_ID/PARENT_ID resolution + sibling reordering, narrow
      # 1-parent-cell gap, delayed coincident/staggered starts, and wrflowinp limit.
      set(TEST_NAME WRF_MultilevelNesting_EdgeCases)
      setup_test()
      resolve_test_exe("" "erf_exec" TEST_EXE)
      add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DBASE_INPUT=${CMAKE_CURRENT_SOURCE_DIR}/test_files/WRF_SiblingNests_NoahMP/WRF_SiblingNests_NoahMP.i"
        "-DNAMELIST=${CMAKE_CURRENT_SOURCE_DIR}/test_files/WRF_SiblingNests_NoahMP/namelist.erf"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLAND_DIR=${PROJECT_SOURCE_DIR}/Exec/RegTests/NoahMP_Ideal"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DGENERATOR=${CURRENT_TEST_BINARY_DIR}/make_edge_fixtures.py"
        "-DCHECKER=${CURRENT_TEST_BINARY_DIR}/check_edge_cases.py"
        "-DREADER_DIR=${PROJECT_SOURCE_DIR}/Exec/Tools"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/RunWRFMultilevelEdgeCases.cmake")
      set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 900
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
        LABELS "regression;wrfinput;noahmp")
      unset(TEST_NAME)

      # Enabled regression for idealized Noah-MP restart parity on both full-size
      # and cropped level-1 refinement patches (active patch smaller than setup file).
      set(TEST_NAME NoahMP_IdealizedCroppedRestart)
      set(CURRENT_TEST_BINARY_DIR "${CMAKE_BINARY_DIR}/Tests/test_files/${TEST_NAME}")
      file(MAKE_DIRECTORY "${CURRENT_TEST_BINARY_DIR}")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_NoahMPLevels/TwoStream_NoahMPLevels.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLAND_DIR=${PROJECT_SOURCE_DIR}/Exec/RegTests/NoahMP_Ideal"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_NOAHMP_LEVELS_CHECKER}"
        "-DONLY_RESTART_PARITY=ON"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/RunTwoStreamNoahMPLevels.cmake")
      set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
        LABELS "regression;noahmp")
      unset(TEST_NAME)

      # The same deck on one rank, which then owns all four ground blocks of each level, on 1
      # and on 4 host threads (erf.noahmp_host_threads): identical plotfiles.
      set(TEST_NAME NoahMP_HostThreads)
      set(CURRENT_TEST_BINARY_DIR "${CMAKE_BINARY_DIR}/Tests/test_files/${TEST_NAME}")
      file(MAKE_DIRECTORY "${CURRENT_TEST_BINARY_DIR}")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      add_test(NAME ${TEST_NAME} COMMAND "${CMAKE_COMMAND}"
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=1"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TwoStream_NoahMPLevels/TwoStream_NoahMPLevels.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLAND_DIR=${PROJECT_SOURCE_DIR}/Exec/RegTests/NoahMP_Ideal"
        "-DFEXTRACT=${FEXTRACT_EXE}"
        "-DFCOMPARE=${FCOMPARE_EXE}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${TWO_STREAM_NOAHMP_LEVELS_CHECKER}"
        "-DONLY_HOST_THREADS=ON"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/RunTwoStreamNoahMPLevels.cmake")
      set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600
        PROCESSORS 4
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
        LABELS "regression;noahmp")
      unset(TEST_NAME)
    endif()
  else()
    message(STATUS "Skipping WRFInput_CroppedParent, WRFInput_DelayedNest, WRFInput_LegacySurfaceTemperature, WRFInput_SurfaceFields, WRFInput_SEBSkinInit, WRFInput_SEBSoilInit, WRFInput_SEBSurfaceMaps, WRFInput_SEBTypeMaps, WRF_SiblingNests_NoahMP, NoahMP_HostThreads, and WRF_MultilevelNesting_EdgeCases: Python netCDF4 and numpy are required")
  endif()
endif()

#=============================================================================
# met_em levels written top-down (Tests/test_files/Metgrid_TopDownLevels): metgrid writes
# the levels above the surface bottom-up for pressure-level input and top-down for
# model-level input such as HRRR's native levels. flip_met_em.py copies the
# Exec/RegTests/MetGrid files to bottom_up/ as they are and to top_down/ with those levels
# reversed; the deck, run from each, must give the same plotfile bit for bit. So must
# Metgrid_TopDownLevels_nz8.i, with 8 cells in z, far fewer than the 34 met_em levels, moist
# and with theta computed on the met_em levels: the reader once kept only nz+1 levels, the
# highest ones of a top-down file. Agreeing is not enough, since both orders could lose the
# same levels, so its runs must also report all 34 levels read and data up to the model top.
# Both decks run in bottom_up/ and top_down/, one level below them (FILE = ../...).
#=============================================================================
if(ERF_ENABLE_NETCDF AND ERF_TEST_PYTHON AND FCOMPARE_EXE AND NOT WIN32)
  execute_process(COMMAND "${ERF_TEST_PYTHON}" -c "import netCDF4, numpy"
                  RESULT_VARIABLE _metgrid_tdl_python_status
                  OUTPUT_QUIET ERROR_QUIET)
  if(_metgrid_tdl_python_status EQUAL 0)
    set(TEST_NAME Metgrid_TopDownLevels)
    set(TEST_FILES_DIR Metgrid_TopDownLevels)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_make "${ERF_TEST_PYTHON} flip_met_em.py ${PROJECT_SOURCE_DIR}/Exec/RegTests/MetGrid > flip.log")
    set(_runs "")
    foreach(_d bottom_up top_down)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${_d}/run.log)
      set(_log8 ${CURRENT_TEST_BINARY_DIR}/${_d}/run_nz8.log)
      string(APPEND _runs " && ( cd ${_d} && rm -rf plt00001 pltnz800001 && ( ${MPI_COMMANDS} ${TEST_EXE} ../${TEST_NAME}.i amrex.call_addr2line=0 > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ( ${MPI_COMMANDS} ${TEST_EXE} ../${TEST_NAME}_nz8.i amrex.call_addr2line=0 > ${_log8} 2>&1 || ( tail -n 40 ${_log8} && false ) ) )")
    endforeach()
    set(_cmp "${MPI_FCOMP_COMMANDS} ${FCOMPARE_EXE} --abort_if_not_all_found bottom_up/plt00001 top_down/plt00001 && ${MPI_FCOMP_COMMANDS} ${FCOMPARE_EXE} --abort_if_not_all_found bottom_up/pltnz800001 top_down/pltnz800001")
    foreach(_d bottom_up top_down)
      string(APPEND _cmp " && grep -q 'Read 34 met_em levels' ${_d}/run_nz8.log && ! grep -q 'met_em data stop below' ${_d}/run_nz8.log")
    endforeach()
    add_test(NAME ${TEST_NAME} COMMAND sh -c "${_make}${_runs} && ${_cmp}")
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;metgrid;netcdf"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/bottom_up/run.log;${CURRENT_TEST_BINARY_DIR}/top_down/run.log;${CURRENT_TEST_BINARY_DIR}/bottom_up/run_nz8.log;${CURRENT_TEST_BINARY_DIR}/top_down/run_nz8.log")
    unset(TEST_FILES_DIR)
  else()
    message(STATUS "Skipping Metgrid_TopDownLevels: Python netCDF4 and numpy are required")
  endif()
endif()

#=============================================================================
# SLM's initial land state from met_em files is the one real.exe would make (issue #5514):
# Tests/test_files/Metgrid_SLM_RealParity holds a 32 x 32 window of a GFS met_em pair, with a
# coastline, a lake, soil categories real.exe changes and soil data on a different terrain,
# and real.exe's (WRF v4.7.1) land fields over the same window (make_test_files.py). The deck
# only initializes; check_metgrid_slm_real_parity.py compares SLM's soil and surface
# temperatures, land use, soil type, LAI and soil moisture, and ERF's land mask, with
# real.exe's, to its single precision.
#=============================================================================
if(ERF_ENABLE_NETCDF AND ERF_TEST_PYTHON AND NOT WIN32)
  execute_process(COMMAND "${ERF_TEST_PYTHON}" -c "import netCDF4, numpy"
                  RESULT_VARIABLE _metgrid_slm_python_status
                  OUTPUT_QUIET ERROR_QUIET)
  if(_metgrid_slm_python_status EQUAL 0)
    set(TEST_NAME Metgrid_SLM_RealParity)
    set(TEST_FILES_DIR Metgrid_SLM_RealParity)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    set(_run "${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i slm.parameter_file=${CMAKE_CURRENT_SOURCE_DIR}/test_files/SLM_AWAKEN/NoahmpTable.TBL amrex.call_addr2line=0")
    set(_check "${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_metgrid_slm_real_parity.py plt_lsm_00000 plt2d00000 real_land_reference.nc")
    # Remove the plotfiles of an earlier pass, so the check cannot pass on old files
    add_test(NAME ${TEST_NAME} COMMAND sh -c
        "rm -rf plt00000 plt2d00000 plt_lsm_00000 plt_lsm_2D_00000 && ( ${_run} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${_check}")
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;metgrid;netcdf;slm"
        ATTACHED_FILES_ON_FAIL "${_log}")
    unset(TEST_FILES_DIR)
  else()
    message(STATUS "Skipping Metgrid_SLM_RealParity: Python netCDF4 and numpy are required")
  endif()
endif()

#=============================================================================
# A constant sea roughness (erf.most.roughness_type_sea = constant,
# Tests/test_files/MOST_ConstantSeaRoughness): the deck runs all-water (erf.is_land = 0)
# and again over land (erf.is_land = 1) with the same options. A water column keeps
# erf.most.z0 and takes the land formulas, so the two runs must agree bit for bit, in the
# 3D and the 2D plotfiles, for each of the three surface temperature branches. The
# Charnock leg shows that the deck's columns are water: there z0 moves off erf.most.z0.
#=============================================================================
if(ERF_TEST_PYTHON)
    function(add_test_most_constant_sea TEST_NAME RUNTIME_OPTIONS CHECK)
      set(TEST_FILES_DIR MOST_ConstantSeaRoughness)
      setup_test()
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_exe "${TEST_EXE} MOST_ConstantSeaRoughness.i amrex.call_addr2line=0 ${RUNTIME_OPTIONS}")
      set(_sea ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}_sea.log)
      set(_land ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}_land.log)
      set(_run "( ${_exe} erf.is_land=0 erf.plot_file_1=pltS erf.plot2d_file_1=plt2dS > ${_sea} 2>&1 || ( tail -n 40 ${_sea} && false ) )")
      if(NOT "${CHECK}" STREQUAL "sea_only")
        set(_run "${_run} && ( ${_exe} erf.is_land=1 erf.plot_file_1=pltL erf.plot2d_file_1=plt2dL > ${_land} 2>&1 || ( tail -n 40 ${_land} && false ) )")
      endif()
      set(_py "${ERF_TEST_PYTHON} check_sea_roughness.py")
      if("${CHECK}" STREQUAL "sea_only")
        set(_check "${_py} z0 plt2dS00003 --z0 0.1 --not")
      else()
        set(_check "${_py} z0 plt2dS00003 --z0 0.1 && ${_py} same pltS00003 pltL00003 && ${_py} same plt2dS00003 plt2dL00003")
      endif()
      add_test(${TEST_NAME} sh -c "rm -rf pltS* pltL* plt2dS* plt2dL* && ${_run} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression" ATTACHED_FILES_ON_FAIL "${_sea};${_land}")
    endfunction(add_test_most_constant_sea)
    add_test_most_constant_sea(MOST_ConstantSeaRoughness_HeatFlux "erf.most.surf_temp_flux=0.1" land)
    # the sounding's surface potential temperature, warmed by the heating rate
    add_test_most_constant_sea(MOST_ConstantSeaRoughness_SurfaceTemperature
        "erf.most.pot_surf_temp=300.0 erf.most.surf_heating_rate=36.0" land)
    add_test_most_constant_sea(MOST_ConstantSeaRoughness_Adiabatic "" land)
    add_test_most_constant_sea(MOST_ConstantSeaRoughness_Charnock
        "erf.most.roughness_type_sea=charnock erf.most.surf_temp_flux=0.1" sea_only)
else()
    message(STATUS "Skipping MOST_ConstantSeaRoughness: Python 3 is required")
endif()

#=============================================================================
# A roughness file on a 2 m grid far from the origin (Tests/test_files/MOST_RoughnessFile):
# every column must take its own z0 with coordinates written in full, rounded to a
# centimeter, in single precision, and listed in another order. A file that lacks a grid
# point, or holds a value or a line that cannot be used, must stop the run with a message
# that names it, instead of leaving z0 = 0 in a column.
#=============================================================================
if(ERF_TEST_PYTHON)
    # EXPECT_STOP: the message the run must stop with; empty for a run that must finish
    function(add_test_most_roughness_file TEST_NAME WRITE_OPTIONS EXPECT_STOP)
      set(TEST_FILES_DIR MOST_RoughnessFile)
      setup_test()
      file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
      if(DEFINED ERF_TEST_EXE AND NOT "${ERF_TEST_EXE}" STREQUAL "")
        resolve_test_exe("" "${ERF_TEST_EXE}" TEST_EXE)
      else()
        resolve_test_exe("" "erf_exec" TEST_EXE)
      endif()
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_py "${ERF_TEST_PYTHON} roughness_file.py")
      set(_run "${MPI_COMMANDS} ${TEST_EXE} MOST_RoughnessFile.i amrex.call_addr2line=0 > ${_log} 2>&1")
      if(EXPECT_STOP)
        set(_check "! ${_run} && grep '${EXPECT_STOP}' ${_log}")
      else()
        set(_check "( ${_run} || ( tail -n 40 ${_log} && false ) ) && ${_py} check plt2d00000 && ${_py} check plt2d00001")
      endif()
      add_test(${TEST_NAME} sh -c "rm -rf plt2d* && ${_py} write roughness.txt ${WRITE_OPTIONS} && ${_check}")
      set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 300 PROCESSORS ${NP}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_most_roughness_file)
    add_test_most_roughness_file(MOST_RoughnessFile_FullDigits "" "")
    add_test_most_roughness_file(MOST_RoughnessFile_Rounded "--digits 2" "")
    add_test_most_roughness_file(MOST_RoughnessFile_SinglePrecision "--single" "")
    add_test_most_roughness_file(MOST_RoughnessFile_Reversed "--digits 2 --reverse" "")
    add_test_most_roughness_file(MOST_RoughnessFile_MissingPoint "--node x+0.8" "missing horizontal model coordinate")
    add_test_most_roughness_file(MOST_RoughnessFile_Duplicate "--node x+2" "line 85: duplicate grid location")
    add_test_most_roughness_file(MOST_RoughnessFile_ZeroValue "--node zero" "line 84: z0 must be finite and strictly positive")
    add_test_most_roughness_file(MOST_RoughnessFile_BadLine "--node comment" "line 84: ")
else()
    message(STATUS "Skipping MOST_RoughnessFile: Python 3 is required")
endif()

#=============================================================================
# Input sounding on refined levels (#4143): each level samples the sounding, and
# the large-scale forcing profiles, at its own cell centers
#=============================================================================
# The two sounding files differ only in their surface line, which lies below every cell
# center, so the initial states must be identical on both levels.
add_test_option_parity(InputSounding_FineLevelInit InputSoundingFineLevels "plt00000"
    OFF_OPTIONS "erf.input_sounding_file=../input_sounding_sfc300"
    ON_OPTIONS  "erf.input_sounding_file=../input_sounding_sfc303")

# Nudging towards the sounding the run started from adds exactly zero on every level:
# theta here (the wind is not nudged, since the sheared wind is advected by the w that the
# theta profile sets going) ...
add_test_option_parity(InputSounding_FineLevelNudging InputSoundingFineLevels "plt00001"
    COMMON_OPTIONS "max_step=1 erf.nudging_u=false"
    OFF_OPTIONS "erf.nudging_from_input_sounding=false"
    ON_OPTIONS  "erf.nudging_from_input_sounding=true erf.tau_nudging=0.5")

# ... and u, v through the momentum sources, over a constant theta so that nothing moves.
add_test_option_parity(InputSounding_FineLevelWindNudging InputSoundingFineLevels "plt00001"
    COMMON_OPTIONS "max_step=1 erf.input_sounding_file=../input_sounding_wind"
    OFF_OPTIONS "erf.nudging_from_input_sounding=false"
    ON_OPTIONS  "erf.nudging_from_input_sounding=true erf.tau_nudging=0.5")

# Large-scale forcing that relaxes the wind towards the sounding's own wind, with no
# tendencies or subsidence, adds exactly zero on every level, refined in z included.
add_test_option_parity(InputSounding_FineLevelLSF InputSoundingFineLevels "plt00001"
    COMMON_OPTIONS "max_step=1 erf.input_sounding_file=../input_sounding_wind"
    OFF_OPTIONS "erf.large_scale_forcing=false"
    ON_OPTIONS  "erf.nudging_from_input_sounding=true erf.large_scale_forcing=true erf.large_scale_forcing_file=../lsf_zero_tendency erf.forcing_timescale=0.5")

# Several soundings (#5152): only the first sets the base state and the initial state.  The
# second sounding here has another surface theta, so a run given both must start exactly as a
# run given the first alone; before the fix the hydrostatic integration started from the
# surface line of the last file.  Ideal integrates from the surface pressure, theta and qv;
# Isentropic also takes the surface theta as the theta of the whole column.
set(_two_soundings "'erf.input_sounding_file=../input_sounding_sfc300 ../input_sounding_sfc303' 'erf.input_sounding_time=0 3600'")
set(_hse_plot "'erf.plot_vars_1=density theta x_velocity z_velocity pres_hse dens_hse'")
foreach(_snd_type Ideal Isentropic)
    add_test_option_parity(InputSounding_SecondSounding_${_snd_type} InputSoundingFineLevels "plt00000"
        COMMON_OPTIONS "erf.sounding_type=${_snd_type} erf.use_gravity=true ${_hse_plot}"
        OFF_OPTIONS "erf.input_sounding_file=../input_sounding_sfc300"
        ON_OPTIONS  "${_two_soundings}")
endforeach()

# The base state does not change in time, so a later sounding must have the surface pressure
# of the first; the files and times must pair up one to one, in increasing time
set(_snd_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/InputSoundingFineLevels)
add_test_abort(InputSounding_SurfacePressureMismatch ${_snd_dir} InputSoundingFineLevels.i
               "every input sounding must have the same surface pressure"
               "'erf.input_sounding_file=input_sounding_sfc300 input_sounding_sfc300_p1005' 'erf.input_sounding_time=0 3600'")
add_test_abort(InputSounding_FileTimeCountMismatch ${_snd_dir} InputSoundingFineLevels.i
               "give one time for each file"
               "'erf.input_sounding_file=input_sounding_sfc300 input_sounding_sfc303'")
add_test_abort(InputSounding_TimesNotIncreasing ${_snd_dir} InputSoundingFineLevels.i
               "erf.input_sounding_time must be strictly increasing"
               "'erf.input_sounding_file=input_sounding_sfc300 input_sounding_sfc303' 'erf.input_sounding_time=3600 0'")
add_test_abort(InputSounding_TimesEqual ${_snd_dir} InputSoundingFineLevels.i
               "erf.input_sounding_time must be strictly increasing"
               "'erf.input_sounding_file=input_sounding_sfc300 input_sounding_sfc303' 'erf.input_sounding_time=0 0'")

#=============================================================================
# Combined advective and diffusive scalar fluxes
#=============================================================================
# erf.combine_scalar_fluxes adds the two fluxes of a scalar at each face and takes one
# divergence instead of two, so it changes the answer by roundoff only.  Each test runs a deck
# with the option off and on and requires the scalars to agree to 1e-9 but not to be identical;
# identical plotfiles would mean that the combined path did not run.  The diffusion under test
# changes these scalars by far more than 1e-9.  A single-precision build cannot separate the two.
if(ERF_PRECISION STREQUAL "DOUBLE")
  # Moist bubble with rain on two levels coupled two-way, so that the combined flux also goes
  # through the flux registers, for each form of the equations
  set(_cf_bubble "max_step=10 erf.plot_int_1=10 erf.check_int=-1 'amr.n_cell=100 4 48' erf.moisture_model=Kessler erf.moistscal_horiz_adv_type=WENO3 erf.moistscal_vert_adv_type=WENO3 erf.dynamic_viscosity=33.33 erf.alpha_T=33.33 erf.alpha_C=33.33 amr.max_level=1 'amr.ref_ratio_vect=2 1 2' erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo=6000 0 0' 'erf.box1.in_box_hi=14000 400 5000' 'erf.plot_vars_1=density theta qv qc'")
  add_test_option_parity(CombinedFluxes_Compressible_TwoLevel MoistBubble "plt00010"
      COMMON_OPTIONS "${_cf_bubble}"
      OFF_OPTIONS "erf.combine_scalar_fluxes=false"
      ON_OPTIONS "erf.combine_scalar_fluxes=true"
      FCOMPARE_RTOL "1.0e-9")
  foreach(_cf_mode Anelastic PseudoIncompressible)
    add_test_option_parity(CombinedFluxes_${_cf_mode}_TwoLevel MoistBubble "plt00010"
        COMMON_OPTIONS "${_cf_bubble} erf.compressibility_type=${_cf_mode} erf.timestepping_type=RK2"
        OFF_OPTIONS "erf.combine_scalar_fluxes=false"
        ON_OPTIONS "erf.combine_scalar_fluxes=true"
        FCOMPARE_RTOL "1.0e-9")
  endforeach()

  # Open y boundaries, where the open-boundary operator replaces the advective tendency, with map
  # factors that vary in x and y, a passive tracer and explicit vertical diffusion
  add_test_option_parity(CombinedFluxes_OpenBC_MapFactor SuperCell_3D "plt00005"
      COMMON_OPTIONS "max_step=5 erf.plot_int_1=5 'amr.n_cell=30 50 48' erf.test_mapfactor_amp=0.1 erf.vert_implicit_fac=0 'erf.plot_vars_1=density theta qv rhoadv_0'"
      OFF_OPTIONS "erf.combine_scalar_fluxes=false"
      ON_OPTIONS "erf.combine_scalar_fluxes=true"
      FCOMPARE_RTOL "1.0e-9")

  # Turbulent kinetic energy with the Deardorff eddy diffusivity above a surface layer
  add_test_option_parity(CombinedFluxes_Deardorff_SurfaceLayer ABL_MOST "plt00010"
      COMMON_OPTIONS "'amr.n_cell=32 32 32' prob.U_0_Pert_Mag=1.0 prob.V_0_Pert_Mag=1.0 prob.W_0_Pert_Mag=0.5 'erf.plot_vars_1=density theta rhoKE'"
      OFF_OPTIONS "erf.combine_scalar_fluxes=false"
      ON_OPTIONS "erf.combine_scalar_fluxes=true"
      FCOMPARE_RTOL "1.0e-9")
endif()

#=============================================================================
# Terrain: decomposition and station output over a hill
#=============================================================================

# Run a deck and check its station series (see Tests/RunStationSeries.cmake):
# MODE single runs it once and hands CHECKS, separated by '|', to the checker;
# analytic compares the series STATION with a closed-form answer, approach
# compares it between runs with and without nudging (OFF_OPTIONS), and abort
# requires a start-up abort containing EXPECTED_MESSAGE.
function(add_test_station_series TEST_NAME TEST_FILES_DIR MODE)
    set(oneValueArgs "RUNTIME_OPTIONS" "CHECKS" "OFF_OPTIONS" "STATION" "EXPECTED_MESSAGE" "LABELS")
    # PARSE_ARGV takes the arguments from ARGV verbatim, so a value that itself
    # holds a ';' (LABELS "regression;obs-nudging") stays one argument.  Passing
    # an unquoted ${ARGN} instead would split it and drop all but the first word.
    cmake_parse_arguments(PARSE_ARGV 3 ADD_TEST_SS "" "${oneValueArgs}" "")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(_nranks ${NP})
    if("${MODE}" STREQUAL "abort")
        set(_nranks 1)
    endif()
    set(_labels "regression;station")
    if(NOT "${ADD_TEST_SS_LABELS}" STREQUAL "")
        set(_labels "${ADD_TEST_SS_LABELS}")
    endif()
    # The checker is named by its target file, which is exact under every
    # generator; the ERF executable is resolved by the runner (it may carry a
    # wildcard for the config subdirectory on Windows)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${_nranks}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DLOG=${test_log}"
        "-DMODE=${MODE}"
        "-DCHECKER=$<TARGET_FILE:erf_station_series_check>"
        "-DCHECKS=${ADD_TEST_SS_CHECKS}"
        "-DSTATION=${ADD_TEST_SS_STATION}"
        "-DRUNTIME_OPTIONS=${ADD_TEST_SS_RUNTIME_OPTIONS}"
        "-DOFF_OPTIONS=${ADD_TEST_SS_OFF_OPTIONS}"
        "-DEXPECTED_MESSAGE=${ADD_TEST_SS_EXPECTED_MESSAGE}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunStationSeries.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${_nranks}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "${_labels}"
        ATTACHED_FILES_ON_FAIL "${test_log};${test_log}.off;${test_log}.checker")
endfunction(add_test_station_series)

# The parity drivers run each leg in a subdirectory, so the sounding is named by
# absolute path.
function(terrain_hill_files TEST_NAME OUT_VAR)
    set(${OUT_VAR} "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME}/input_sounding" PARENT_SCOPE)
endfunction()

# Two levels over a 100 m hill on a terrain-fitted mesh.  The zero-gradient
# condition below the mesh is corrected by the terrain slope times a lateral
# gradient that each box can only take one-sided in its outermost ghost
# columns, so the copies of a ghost cell below the ground differed between
# boxes, and the refined level, which interpolates from coarse ghost cells,
# moved with the decomposition (x-velocity 9.4e-6 apart on level 1 after 20
# steps).  The copies are now made to agree (BelowGroundGhostSync), and the
# answer must not depend on the decomposition.
terrain_hill_files(Terrain2Lev_Hill_BoxParity _hill_files)
add_test_box_parity(Terrain2Lev_Hill_BoxParity TerrainHill "plt00020"
    COMMON_OPTIONS "${_hill_files}"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64"
    DATALOG "Output_Stations/gate.dat"
    DATALOG_SIGDIGITS 10)

# The same with the refined level starting 100 m up, so that none of its boxes
# reaches the ground: the synchronization has no cells below the ground to own
# on that level and must leave it alone (a first version copied from boxes
# that do not reach the bottom, and the run aborted in Debug).
terrain_hill_files(Terrain2Lev_HillAloft_BoxParity _hill_files)
add_test_box_parity(Terrain2Lev_HillAloft_BoxParity TerrainHill "plt00020"
    COMMON_OPTIONS "${_hill_files} erf.box1.in_box_lo=400.0 200.0 100.0"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64")

# Station output over terrain: a height above the local terrain is measured
# from the ground at the station, so a series asked for 40 m above the terrain
# on the flank of the hill must be the series asked for at 93.08 m above z = 0
# (the ground is 53.08 m up there).  They agree to 1.4e-5 m/s on the fitted
# mesh and 1.2e-4 m/s over the immersed hill, and to 3e-6 K.  The previous
# code fails both: it interpolated the ground from cell averages between cell
# centers, 3.4 m too low on the flank (0.047 m/s away on the fitted mesh), and
# with immersed-forcing terrain it measured the height from the flat bottom of
# the mesh, so the series was the flow inside the hill (3.8 m/s away).
add_test_station_series(StationSampling_FittedTerrain TerrainHill single
    RUNTIME_OPTIONS "amr.max_level=0 erf.station_names=mast mastabs erf.mastabs.field=x_velocity y_velocity theta erf.mastabs.x=700.0 erf.mastabs.y=400.0 erf.mastabs.height_abs=93.08"
    CHECKS "equal a=@RUN@/Output_Stations/mast.dat:2 b=@RUN@/Output_Stations/mastabs.dat:2 tol=0.005|equal a=@RUN@/Output_Stations/mast.dat:4 b=@RUN@/Output_Stations/mastabs.dat:4 tol=0.001")

add_test_station_series(StationSampling_ImmersedTerrain TerrainHill single
    RUNTIME_OPTIONS "amr.max_level=0 erf.terrain_type=ImmersedForcing erf.immersed_forcing_substep=true eb2.small_volfrac=0.005 erf.station_names=mast mastabs erf.mastabs.field=x_velocity y_velocity theta erf.mastabs.x=700.0 erf.mastabs.y=400.0 erf.mastabs.height_abs=93.08"
    CHECKS "equal a=@RUN@/Output_Stations/mast.dat:2 b=@RUN@/Output_Stations/mastabs.dat:2 tol=0.005|equal a=@RUN@/Output_Stations/mast.dat:4 b=@RUN@/Output_Stations/mastabs.dat:4 tol=0.001")

# The same hill as immersed-forcing terrain through a checkpoint at step 7, to step
# 20, on one level and on the deck's two. A restart rebuilt the blanking without
# clearing the almost-fluid cells of the hill's tails (eb2.small_volfrac), so the
# wall law acted there after the restart only: 0.2 m/s in u at step 20 on one level.
# Both legs compare at zero tolerance.
# The runner is a cmake -P script (MPI, not Windows).
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(ImmersedTerrain_Hill_Restart TerrainHill 7 20
    COMMON_OPTIONS "amr.max_level=0 erf.terrain_type=ImmersedForcing erf.immersed_forcing_substep=true eb2.small_volfrac=0.005 erf.plot_vars_1=density x_velocity y_velocity z_velocity theta terrain_IB_mask"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(ImmersedTerrain_Hill_TwoLevel_Restart TerrainHill 7 20
    COMMON_OPTIONS "erf.terrain_type=ImmersedForcing erf.immersed_forcing_substep=true eb2.small_volfrac=0.005 erf.plot_vars_1=density x_velocity y_velocity z_velocity theta terrain_IB_mask"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# A restart that re-makes the level-0 grids (erf.regrid_level_0_on_restart, and the
# same branch ERF::restart takes on its own when the checkpoint has fewer level-0
# boxes than there are ranks).  The remake used to copy the old state onto the new
# grids offering its ghost cells as a source, and ReadCheckpointFile leaves those at
# bogus_large_value, so valid cells of the new grids came out of the remake holding
# 1e150 and the first estTimeStep trapped on the cast of fixed_dt/dt_sub_max (issue
# 4225).  RESTART_OPTIONS, not COMMON_OPTIONS: max_grid_size must move on the restart
# leg alone, or this becomes a box-parity test.  max_grid_size_z is left spanning the
# column because the vertical diffusion is implicit and define_column_kextent refuses
# a split column.  Terrain2Lev_Hill_BoxParity already holds this deck decomposition
# independent under the same 8/8/64 split; both legs here in fact come out bit-for-bit
# equal, flat mesh and terrain-fitted alike, so they are held at zero tolerance.
# ALLOW_DIFF_GRIDS because the restart leg writes its plotfile on the re-made grids.
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(TerrainHill_RegridOnRestart TerrainHill 7 20
    COMMON_OPTIONS  "amr.max_level=0 erf.terrain_type=None"
    RESTART_OPTIONS "erf.regrid_level_0_on_restart=1 amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64"
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(TerrainHill_RegridOnRestart_Fitted TerrainHill 7 20
    COMMON_OPTIONS  "amr.max_level=0"
    RESTART_OPTIONS "erf.regrid_level_0_on_restart=1 amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64"
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# A regrid that re-makes an existing fine level over the same cells on a new box layout
# (erf-model/ERF#5228).  The restart leg alone halves amr.max_grid_size, so the first regrid
# after the restart re-chops level 1 from 2 boxes into 8.  A regrid used to fill the base
# state of a re-made level by interpolation from level 0, which next to the walls is out of
# hydrostatic balance, so the first c/f ghost cells changed and so did the answer (level-1
# y_velocity by 1e-2 one step later).  1 rank for all legs, so only the fine layout changes.
add_test_restart_parity(RegridFineLevelOnRestart RegridFineLevelOnRestart 16 40
    RESTART_OPTIONS "amr.max_grid_size=8"
    CHK_NRANKS 1 RESTART_NRANKS 1
    ALLOW_DIFF_GRIDS FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")

# The same deck, checkpointed on 1 rank and continued on 2 (erf-model/ERF#5236): level 0 is
# re-made on restart, and level 1 is re-chopped by the first regrid after it
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(RegridFineLevelOnRestart_MoreRanks RegridFineLevelOnRestart 16 40
    CHK_NRANKS 1 RESTART_NRANKS 2
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# The automatic branch, end to end and with nothing set. ERF::restart re-makes the level-0
# grids on its own when the checkpoint has fewer level-0 boxes than there are ranks, and a
# fresh start gives level 0 exactly NProcs() boxes, so writing the checkpoint on one rank and
# restarting on two is enough to take it. That is what a user gets by continuing a run on more
# ranks than it was written with -- no flag, no warning -- and before #4240 it silently
# corrupted the state rather than failing. Nothing else covers a rank count that changes
# across the checkpoint: every other restart test runs all three legs at the same width.
#
# The straight leg runs at the restart's rank count, so the comparison isolates the restart
# rather than the decomposition. This deck carries none of the state the level-0 remake drops,
# so it is required to be bit-for-bit exact; a deck that does carry such state is refused by
# the guard instead, which the RefusesOnMoreRanks case below asserts.
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(TerrainHill_RestartOnMoreRanks TerrainHill 7 20
    COMMON_OPTIONS "amr.max_level=0 erf.terrain_type=None"
    CHK_NRANKS 1 RESTART_NRANKS 2
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# The state that only the checkpoint carries. These used to be refused, because the level-0
# remake rebuilt the level through init_stuff and dropped them; now the checkpoint is read
# straight onto the new grids, so each is simply required to survive. Three categories the
# TerrainHill deck can switch on: the microphysics accumulators, the velocity time averages
# and the interval means. The first runs on the automatic branch -- checkpoint on one rank,
# restart on two, nothing set -- because that is how a user reaches this without asking.
if(ERF_ENABLE_MPI AND NOT WIN32)
# PLT2DFILE because rain_accum is a surface field: the 3D plotfile carries none, so without
# it this would compare density and velocity -- which the remake never lost -- and pass while
# the accumulator silently restarted from zero.
add_test_restart_parity(TerrainHill_RegridOnRestart_Moisture TerrainHill 7 20
    COMMON_OPTIONS "amr.max_level=0 erf.terrain_type=None erf.moisture_model=Kessler erf.plot2d_vars_1=precip_rain_accum"
    CHK_NRANKS 1 RESTART_NRANKS 2
    PLT2DFILE "plt2d_1_00020"
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
add_test_restart_parity(TerrainHill_RegridOnRestart_TimeAvg TerrainHill 7 20
    COMMON_OPTIONS  "amr.max_level=0 erf.terrain_type=None erf.time_avg_vel=true erf.plot_vars_1=density x_velocity y_velocity theta u_t_avg v_t_avg umag_t_avg"
    RESTART_OPTIONS "erf.regrid_level_0_on_restart=1 amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64"
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
# Zero tolerance, like the other two: issue 4243 is fixed. It was not the regrid and not the
# checkpoint I/O -- a fresh start kept its t=0 sample in the averaging window unless an
# initial plotfile happened to flush it, so the straight leg (which writes plt00000) and the
# checkpoint leg (erf.plot_int_1=-1, which does not) normalized by a different number of
# samples. A fresh start now always drops that sample at the end of initialization, so the
# window at step 1 no longer depends on the output cadence.
add_test_restart_parity(TerrainHill_RegridOnRestart_IntervalMeans TerrainHill 7 20
    COMMON_OPTIONS  "amr.max_level=0 erf.terrain_type=None erf.compute_mean_vars=true erf.plot_vars_1=density x_velocity theta u_mean v_mean w_mean theta_mean"
    RESTART_OPTIONS "erf.regrid_level_0_on_restart=1 amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64"
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# The same deck with no regrid and no rank change: the plain restart that issue 4243 was
# actually reported against. The regrid case above would also catch a lost window, but it
# moves the grids at the same time, so a failure there does not say which half broke. No deck
# setting erf.compute_mean_vars was registered as a restart-parity case before this, which is
# why the t=0 sample asymmetry survived in the first place.
# The runner is a cmake -P script (MPI, not Windows), as for every case above.
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(TerrainHill_Restart_IntervalMeans TerrainHill 7 20
    COMMON_OPTIONS "amr.max_level=0 erf.terrain_type=None erf.compute_mean_vars=true erf.plot_vars_1=density x_velocity theta u_mean v_mean w_mean theta_mean"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# erf.init_vels_from_checkpoint on grids other than the checkpoint's (issue 5376): write
# chk00005 on 16^3 boxes, start again on 8^3 boxes (and one rank fewer) reading the
# velocities from it, and require them to equal the checkpoint run's exactly.
set(TEST_NAME InitVelsFromCheckpoint)
setup_test()
resolve_test_exe("" "erf_exec" TEST_EXE)
add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
    "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
    "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
    "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
    "-DNRANKS=${NP}"
    "-DTEST_EXE=${TEST_EXE}"
    "-DCONFIG=$<CONFIG>"
    "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i"
    "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
    "-DFCOMPARE=${FCOMPARE_EXE}"
    -P ${PROJECT_SOURCE_DIR}/Tests/RunInitVelsFromCheckpoint.cmake)
set_tests_properties(${TEST_NAME}
    PROPERTIES
    TIMEOUT 600
    PROCESSORS ${NP}
    WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
    LABELS "regression;restart"
    ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/chk_run.log;${CURRENT_TEST_BINARY_DIR}/init_run.log")
unset(TEST_NAME)

# SLM across a restart. Nothing covered this: the two SLM decks in the tree are gated behind
# ERF_TEST_ENABLE_EXTRA_LSM_TESTS and need input files this repository does not carry, so an
# SLM restart was never exercised at all -- which is how the failure reported on issue 4225
# (SLM stopping on t_canop > tfriz after a restart) got in.
#
# PLT2DFILE is plt_lsm_2D, not an erf.plot2d file: SLM keeps prognostic state ERF does not
# expose through lsm_data -- t_canop, t_skin, t_ground_skin, t_cas, q_cas, mw, mws,
# wet_canop -- and plt_lsm_2D is the only output that carries it. erf.plot_lsm in the deck
# writes it alongside plotfile 1, so the runner's existing plot_int_1 cadence drives it. The
# 3D comparison alone would see the atmosphere and pass while the canopy state silently
# restarted from its initialization value.
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(SLM_Restart SLM_Restart 7 20
    PLT2DFILE "plt_lsm_2D_00020"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# The same deck across a level-0 regrid (issue 4225). SLM does its own checkpoint I/O, and
# it and the mapped LSM fields are read on the checkpoint's grids and redistributed onto the
# restart's. Checkpoint on one rank and restart on two to reach the automatic branch without
# setting anything; REQUIRE_LEVEL0_REMAKE holds it to having regridded. plt_lsm_2D carries
# the canopy and skin state, which the 3D plotfile would not show restarting from its
# initialization value.
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(SLM_RegridOnRestart SLM_Restart 7 20
    PLT2DFILE "plt_lsm_2D_00020"
    CHK_NRANKS 1 RESTART_NRANKS 2
    ALLOW_DIFF_GRIDS REQUIRE_LEVEL0_REMAKE FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# The same deck with a refined patch made at initialization (issue 4371). Level 1 took its
# SLM state from level 0 before either level had seen the atmosphere, so t_canop was set from
# a zero tref and the first SLM advance on level 1 stopped on t_canop > tfriz.
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_restart_parity(SLM_TwoLevel_Restart SLM_Restart 7 20
    COMMON_OPTIONS "amr.max_level=1 amr.blocking_factor=4 erf.refinement_indicators=box1 erf.box1.in_box_lo=100.0 100.0 0.0 erf.box1.in_box_hi=300.0 300.0 100.0"
    PLT2DFILE "plt_lsm_2D_00020"
    FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")

# The same, restarted with a smaller amr.max_grid_size, so the first regrid remakes level 1 on
# new boxes over the same region (issue 5177). SLM keeps the state it carries from step to step
# outside lsm_data (canopy and puddle water, the canopy, canopy-air and ground temperatures, snow
# albedo and age) across the remake, so the run ends as the straight one does.
add_test_restart_parity(SLM_TwoLevel_RemakeLevel SLM_Restart 10 20
    COMMON_OPTIONS "amr.max_level=1 amr.blocking_factor=4 erf.regrid_int=2 erf.refinement_indicators=box1 erf.box1.in_box_lo=100.0 100.0 0.0 erf.box1.in_box_hi=300.0 300.0 100.0"
    RESTART_OPTIONS "amr.max_grid_size=4"
    PLT2DFILE "plt_lsm_2D_00020"
    ALLOW_DIFF_GRIDS FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
endif()

# SLM does not treat a frozen canopy (issue 4467): the canopy starts at the reference-level air
# temperature, so the same deck under a sounding at 265 K stops at the start of the run.
add_test_abort(SLM_FrozenCanopyAbort
               ${CMAKE_CURRENT_SOURCE_DIR}/test_files/SLM_Restart
               SLM_Restart.i
               "SLM does not treat a frozen canopy"
               "erf.input_sounding_file=input_sounding_frozen")

# A level made from a coarser one after the atmosphere is coupled, or remade by a regrid, starts
# its canopy from the reference-level air state of the level it came from (issue 5163); it was
# 0 K, so the first SLM step stopped on the frozen-canopy check. It also keeps level 0's soil
# nudging targets, the soil state at the start of the run, rather than taking the soil state at
# the time it was made (issue 5178). The deck runs one level to step 50, by which time the soil
# has moved away from its targets, then restarts (a) with a refined patch, made from level 0 at
# the first regrid, and (b) from a two-level checkpoint with the patch moved, so the first
# regrid remakes level 1. Each leg must reach step 60, its log must show it took the path it is
# meant to, and the soil nudging of every level-1 column must be close to level 0's
# (check_slm_soil_targets.py).
if(NOT WIN32 AND ERF_TEST_PYTHON)
  function(add_test_slm_new_level_canopy TEST_NAME)
    set(TEST_FILES_DIR SLM_Restart)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    set(_run "${MPI_COMMANDS} ${TEST_EXE} SLM_Restart.i erf.plot_int_1=60 amr.blocking_factor=4 erf.regrid_int=2 erf.refinement_indicators=box1")
    set(_check "${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_slm_soil_targets.py plt_lsm_00060")
    set(_patch "'erf.box1.in_box_lo=100.0 100.0 0.0' 'erf.box1.in_box_hi=300.0 300.0 100.0'")
    set(_moved "'erf.box1.in_box_lo=200.0 200.0 0.0' 'erf.box1.in_box_hi=400.0 400.0 100.0'")
    # Remove the checkpoints, plotfiles and logs of an earlier pass, so a leg cannot pass on old files
    add_test(${TEST_NAME} sh -c
        "rm -rf one_chk* two_chk* plt0* plt_lsm* ${_log}.* && ( ${_run} ${_patch} amr.max_level=0 max_step=50 erf.check_file=one_chk erf.check_int=50 > ${_log}.one 2>&1 || ( tail -n 40 ${_log}.one && false ) ) && ( ${_run} ${_patch} amr.max_level=1 max_step=60 erf.restart=one_chk00050 > ${_log}.new 2>&1 || ( tail -n 40 ${_log}.new && false ) ) && grep -q 'NEW BA FROM COARSE AT LEVEL 1' ${_log}.new && ${_check} && ( ${_run} ${_patch} amr.max_level=1 max_step=50 erf.check_file=two_chk erf.check_int=50 > ${_log}.two 2>&1 || ( tail -n 40 ${_log}.two && false ) ) && ( ${_run} ${_moved} amr.max_level=1 max_step=60 erf.restart=two_chk00050 > ${_log}.moved 2>&1 || ( tail -n 40 ${_log}.moved && false ) ) && grep -q 'REMAKING WITH NEW BA AT LEVEL 1' ${_log}.moved && ${_check}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}.one;${_log}.new;${_log}.two;${_log}.moved")
  endfunction(add_test_slm_new_level_canopy)
  add_test_slm_new_level_canopy(SLM_NewLevelCanopy)
endif()

# The same for terrain carried by an embedded boundary: the mesh is flat there
# too, so the ground under the station is the surface the EB was built from and
# not the bottom of the mesh.  The hill is 50 m up at the station, so 40 m above
# the terrain is 90 m above z = 0.  Measuring from the mesh instead puts the
# station at 40 m, inside the hill, where the velocity is held at zero and the
# checker reports a constant series.
#add_test_station_series(StationSampling_EBTerrain HillEB single
#    RUNTIME_OPTIONS "erf.station_names=mast mastabs erf.mastabs.field=x_velocity theta erf.mastabs.x=400.0 erf.mastabs.y=10.0 erf.mastabs.height_abs=90.0"
#    CHECKS "equal a=@RUN@/Output_Stations/mast.dat:2 b=@RUN@/Output_Stations/mastabs.dat:2 tol=0.001")

#=============================================================================
# Observation nudging
#=============================================================================

# The obs-nudging tests run through add_test_station_series (above), in its
# analytic, approach, single and abort modes.

# A uniform flow relaxing to a target linear in time: u, v and theta at three
# heights of a probe far from the station must follow the closed form (see the
# deck).  The error is a few 1e-6 at dt / tau = 1/20; 1e-4 still fails a rate,
# time interpolation or target that is wrong by a percent.
add_test_station_series(ObsNudging_Uniform ObsNudging_Uniform analytic
    STATION "probe"
    LABELS "regression;obs-nudging"
    CHECKS "col=2 phi0=4.0 a=6.0 b=0.01 tau=20.0 tol=1.0e-4|col=7 phi0=1.0 a=-1.0 b=0.0 tau=20.0 tol=1.0e-4|col=13 phi0=300.0 a=301.0 b=0.005 tau=20.0 tol=1.0e-4")

# The same flow with the band mean +- sigma: u and theta start below the band
# and v above it, so each relaxes to the near edge, mean - sigma (u: 6 - 0.5,
# theta: 301 - 0.2) or mean + sigma (v: -1 + 0.25), and never enters it.
add_test_station_series(ObsNudging_Uniform_SigmaBand ObsNudging_Uniform analytic
    RUNTIME_OPTIONS "erf.obs_nudging.sigma_factor=1.0"
    STATION "probe"
    LABELS "regression;obs-nudging"
    CHECKS "col=2 phi0=4.0 a=5.5 b=0.01 tau=20.0 tol=1.0e-4|col=7 phi0=1.0 a=-0.75 b=0.0 tau=20.0 tol=1.0e-4|col=13 phi0=300.0 a=300.8 b=0.005 tau=20.0 tol=1.0e-4")

# Over a hill on a terrain-fitted mesh, with a refined level from the ground up:
# after 10 s the nudged run must be closer than the free one to the measurements
# interpolated to that time (mast: u 7.0167, v 0.5083, theta 300.5083 at 40 m;
# lidar gate at 120 m: u 6.4083, w 0.4), by the factors below.  The ratios
# measured when the test was written are 0.53, 0.60, 0.36, 0.50 and 0.71.
add_test_station_series(ObsNudging_Hill ObsNudging_Hill approach
    LABELS "regression;obs-nudging"
    OFF_OPTIONS "erf.nudging_from_observations=false"
    CHECKS "series=mast col=2 target=7.0167 factor=0.7|series=mast col=3 target=0.5083 factor=0.75|series=mast col=4 target=300.5083 factor=0.6|series=gate col=2 target=6.4083 factor=0.7|series=gate col=3 target=0.4 factor=0.85")

# The parity drivers run each leg in a subdirectory, so the deck's data files
# are named by absolute path.
function(obs_nudging_hill_files TEST_NAME OUT_VAR)
    set(_d "${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME}")
    set(${OUT_VAR} "erf.input_sounding_file=${_d}/input_sounding erf.obs_nudging.mast.file=${_d}/mast.txt erf.obs_nudging.lidar.file=${_d}/lidar.txt" PARENT_SCOPE)
endfunction()

# The nudging reads a face's neighbors (the density, the mesh and the terrain
# under it), the terrain is gathered from the boxes that touch the ground, and
# the two copies of a face on a periodic boundary must see the same distance to
# every station, so the answer is checked across a change of decomposition on
# both levels, with the station series compared as well as the plotfile.
obs_nudging_hill_files(ObsNudging_Hill_BoxParity _obs_files)
add_test_box_parity(ObsNudging_Hill_BoxParity ObsNudging_Hill "plt00020"
    COMMON_OPTIONS "${_obs_files}"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64"
    DATALOG "Output_Stations/gate.dat"
    DATALOG_SIGDIGITS 10)

# The same hill as an immersed boundary in a flat mesh: the station heights are
# measured from the immersed terrain surface, 53 m up at the stations, so the
# nudging reaches the station series (placed at the absolute heights 93.08 and
# 173.08 m) only if the terrain under the stations is found.  The ratios
# measured when the test was written are 0.72, 0.74, 0.52, 0.46 and 0.79.
add_test_station_series(ObsNudging_HillIF ObsNudging_HillIF approach
    LABELS "regression;obs-nudging"
    OFF_OPTIONS "erf.nudging_from_observations=false"
    CHECKS "series=mast col=2 target=7.0167 factor=0.85|series=mast col=3 target=0.5083 factor=0.85|series=mast col=4 target=300.5083 factor=0.7|series=gate col=2 target=6.4083 factor=0.65|series=gate col=3 target=0.4 factor=0.9")

function(obs_nudging_hillif_files TEST_NAME OUT_VAR)
    set(_d "${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME}")
    set(${OUT_VAR} "erf.input_sounding_file=${_d}/input_sounding erf.obs_nudging.mast.file=${_d}/mast.txt erf.obs_nudging.lidar.file=${_d}/lidar.txt" PARENT_SCOPE)
endfunction()
obs_nudging_hillif_files(ObsNudging_HillIF_BoxParity _obs_files)
add_test_box_parity(ObsNudging_HillIF_BoxParity ObsNudging_HillIF "plt00020"
    COMMON_OPTIONS "${_obs_files}"
    REFERENCE_OPTIONS "amr.max_grid_size=1024"
    SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 amr.max_grid_size_z=64"
    DATALOG "Output_Stations/gate.dat"
    DATALOG_SIGDIGITS 10)

# Every input the nudging checks must be refused at start-up, before the first
# step, with a message that names it.  Each test changes one input of a deck
# that otherwise runs.
foreach(_case IN ITEMS
        "NoTau|StationSampling|erf.nudging_from_observations=true|needs erf.obs_nudging.tau"
        "NoStations|StationSampling|erf.nudging_from_observations=true erf.obs_nudging.tau=10|needs erf.obs_nudging.stations"
        "EBTerrain|StationSampling|erf.nudging_from_observations=true erf.terrain_type=EB|does not support erf.terrain_type = EB"
        "NegativeTau|ObsNudging_Uniform|erf.obs_nudging.tau=-1|erf.obs_nudging.tau must be positive"
        "ZeroRadius|ObsNudging_Uniform|erf.obs_nudging.horizontal_radius=0|horizontal_radius must be positive"
        "NegativeSigma|ObsNudging_Uniform|erf.obs_nudging.sigma_factor=-1|sigma_factor must not be negative"
        "NothingNudged|ObsNudging_Uniform|erf.obs_nudging.nudge_wind=false erf.obs_nudging.nudge_w=false erf.obs_nudging.nudge_theta=false|nothing would be nudged"
        "NoUsableStation|ObsNudging_Uniform|erf.obs_nudging.nudge_wind=false erf.obs_nudging.nudge_theta=false|no station measures any of the quantities"
        "EpochNoDate|ObsNudging_Uniform|erf.obs_nudging.time_type=epoch|needs the run to know its start date"
        "BadTimeType|ObsNudging_Uniform|erf.obs_nudging.time_type=utc|must be elapsed or epoch"
        "BadWindFrame|ObsNudging_Uniform|erf.obs_nudging.mast.wind_frame=north|wind_frame must be earth or grid"
        "BadHeightRef|ObsNudging_Uniform|erf.obs_nudging.mast.height_ref=asl|height_ref must be agl or msl"
        "MissingFile|ObsNudging_Uniform|erf.obs_nudging.mast.file=no_such_station.txt|cannot open 'no_such_station.txt'"
        "BadColumn|ObsNudging_Uniform|erf.obs_nudging.mast.file=bad_columns_station.txt|unknown column 'pressure'"
        "HeightMismatch|ObsNudging_Uniform|erf.obs_nudging.mast.file=mismatched_heights_station.txt|does not match the heights of the first time"
        "XYAndLatLon|ObsNudging_Uniform|erf.obs_nudging.mast.lat=40.0 erf.obs_nudging.mast.long=-105.0|give either lat/long or x/y, not both"
        "LatLonNoArrays|ObsNudging_Uniform|erf.obs_nudging.stations=geo erf.obs_nudging.geo.file=uniform_station.txt erf.obs_nudging.geo.lat=40.0 erf.obs_nudging.geo.long=-105.0|lat/long needs a run with latitude/longitude arrays"
        "OutsideDomain|ObsNudging_Uniform|erf.obs_nudging.mast.x=5000.0|is outside the problem domain"
        "LevelOffGround|ObsNudging_Hill|erf.box1.in_box_lo=400.0 200.0 100.0|do not reach the bottom of the domain")
    string(REPLACE "|" ";" _fields "${_case}")
    list(GET _fields 0 _name)
    list(GET _fields 1 _deck)
    list(GET _fields 2 _options)
    list(GET _fields 3 _message)
    add_test_station_series(ObsNudging_Abort_${_name} ${_deck} abort
        LABELS "regression;obs-nudging"
        RUNTIME_OPTIONS "${_options}"
        EXPECTED_MESSAGE "${_message}")
endforeach()

# The targets are interpolated in time from the run time and the terrain is
# rebuilt from the grids, so a restart must continue the run exactly.
obs_nudging_hill_files(ObsNudging_Hill_Restart _obs_files)
add_test_restart_parity(ObsNudging_Hill_Restart ObsNudging_Hill 10 20
    COMMON_OPTIONS "${_obs_files}"
    DATALOG "Output_Stations/mast.dat"
    DATALOG_SIGDIGITS 10)

#=============================================================================
# Smagorinsky2D on terrain: WRF smag2d_km limits and the diffusive time-step check
#=============================================================================
# Steep ridge (alpha about 19.5 in the first cells), 3 km grid, Smagorinsky2D + MRF, no numerical
# diffusion.  Measured with erf_exec (Release, 2 ranks, 6 simulated hours per run): the unlimited
# closure survives dt = 45 s and fails from 46 s; with erf.smag2d_slope_limiter it survives to
# 70 s and fails at 75 s, the same edge as with no LES at all.  The test runs the limiter at
# 65 s, and the control (no limiter) at 65 s must fail (it does at step 2).
add_test_smag2d_ridge(Smag2D_Ridge_SteepLimiter steep "plt00060"
    OPTIONS "erf.smag2d_slope_limiter=true erf.fixed_dt=65 erf.fixed_mri_dt_ratio=40 max_step=60 erf.plot_int_1=60"
    CONTROL_OPTIONS "erf.fixed_dt=65 erf.fixed_mri_dt_ratio=40 max_step=60 erf.plot_int_1=60"
    ALPHA_MIN 15
    WMAX 15)
# The opt-in diffusive check warns on this deck and leaves the answer unchanged, with an
# adaptive dt so that a check that moved dt would show.
add_test_smag2d_ridge(Smag2D_Ridge_DiffusiveCheck check "plt00010"
    OPTIONS "erf.fixed_dt=-1 max_step=10 erf.plot_int_1=10"
    DIFFUSIVE_CFL 0.3)
# erf.diffusive_dt_limit sets an adaptive dt and is never exceeded; the first diffusive dt
# (4.7135 s in the reference run, Release, 1 and 2 ranks) must match to 2 %.  It was 3.6881 s
# while the deck's surface layer was queried 10 m above the surface; the default reference is
# now the first cell center, 18.5 to 25 m here (erf-model/ERF#4935).
add_test_smag2d_ridge(Smag2D_Ridge_DiffusiveLimit limit "plt00010"
    OPTIONS "erf.fixed_dt=-1 max_step=10 erf.plot_int_1=10"
    DIFFUSIVE_CFL 0.2
    REF_DIFFUSIVE_DT_LO 4.6192
    REF_DIFFUSIVE_DT_HI 4.8077)

# Each new input is checked at start-up and aborts naming itself.  add_test_abort runs through
# `sh -c ... | tee`, so these sit under the same guard as its other use.
if(ERF_ENABLE_MPI AND NOT WIN32)
set(_smag2d_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Smag2D_Ridge)
add_test_abort(Smag2D_Abort_SlopeWithout2D ${_smag2d_dir} Smag2D_Ridge.i
               "apply only to erf.les_type = Smagorinsky2D"
               "erf.les_type=Smagorinsky erf.Cs=0.1 erf.pbl_type=None erf.smag2d_slope_limiter=true")
add_test_abort(Smag2D_Abort_CapWithout2D ${_smag2d_dir} Smag2D_Ridge.i
               "apply only to erf.les_type = Smagorinsky2D"
               "erf.les_type=None erf.smag2d_kh_cap=10")
add_test_abort(Smag2D_Abort_CapNegative ${_smag2d_dir} Smag2D_Ridge.i
               "erf.smag2d_kh_cap must be >= 0"
               "erf.smag2d_kh_cap=-1")
add_test_abort(Smag2D_Abort_SlopeWithoutTerrain ${_smag2d_dir} Smag2D_Ridge.i
               "erf.smag2d_slope_limiter requires erf.terrain_type"
               "erf.terrain_type=None erf.grid_stretching_ratio=0 prob.custom_terrain_type=None erf.smag2d_slope_limiter=true")
add_test_abort(Smag2D_Abort_CapWithEB ${CMAKE_CURRENT_SOURCE_DIR}/test_files/HillEB HillEB.i
               "erf.smag2d_kh_cap is not supported with erf.terrain_type = EB"
               "erf.les_type=Smagorinsky2D erf.Cs=0.1 erf.smag2d_kh_cap=10")
# EB advection has no WENO: in a Release build the fields were silently not advected (#4876).
# The moist scalars default to WENO3, so they abort with moisture on and no choice given.
add_test_abort(EBAdvection_Abort_WenoScalars ${CMAKE_CURRENT_SOURCE_DIR}/test_files/HillEB HillEB.i
               "erf.dryscal_horiz_adv_type = WENO5 is not supported with erf.terrain_type = EB"
               "erf.dryscal_horiz_adv_type=WENO5")
add_test_abort(EBAdvection_Abort_WenoDycore ${CMAKE_CURRENT_SOURCE_DIR}/test_files/HillEB HillEB.i
               "erf.dycore_vert_adv_type = WENOZ5 is not supported with erf.terrain_type = EB"
               "erf.dycore_vert_adv_type=WENOZ5")
add_test_abort(EBAdvection_Abort_MoistDefault ${CMAKE_CURRENT_SOURCE_DIR}/test_files/HillEB HillEB.i
               "erf.moistscal_horiz_adv_type = WENO3 is not supported with erf.terrain_type = EB"
               "erf.moisture_model=Kessler")
add_test_abort(DiffusiveDt_Abort_CflRange ${_smag2d_dir} Smag2D_Ridge.i
               "erf.diffusive_cfl must be in"
               "erf.diffusive_cfl=1.5")
add_test_abort(DiffusiveDt_Abort_CflUnused ${_smag2d_dir} Smag2D_Ridge.i
               "erf.diffusive_cfl is used only with"
               "erf.diffusive_dt_check=false erf.diffusive_cfl=0.3")
add_test_abort(DiffusiveDt_Abort_LimitFixedDt ${_smag2d_dir} Smag2D_Ridge.i
               "erf.diffusive_dt_limit = true cannot change erf.fixed_dt"
               "erf.diffusive_dt_limit=true")
add_test_abort(DiffusiveDt_Abort_LimitNoClosure ${_smag2d_dir} Smag2D_Ridge.i
               "erf.diffusive_dt_limit = true needs diffusion to limit"
               "erf.diffusive_dt_limit=true erf.fixed_dt=-1 erf.les_type=None erf.pbl_type=None")
# The check counts molecular diffusion: CouetteFlow_ImplicitCF has no eddy-diffusivity closure,
# and its molecular viscosity gives a Fourier number of 11.2 at level 0 with dt = 0.2 (the explicit
# vertical diffusion of w; u and v are implicit).  Before, the check reported 0 there.  dt is set
# here because the deck runs at dt = 0.01, where the Fourier number is only about 0.56.
add_test_abort(DiffusiveDt_CheckMolecular ${CMAKE_CURRENT_SOURCE_DIR}/test_files/CouetteFlow_ImplicitCF
               CouetteFlow_ImplicitCF.i
               "WARNING: explicit diffusion at level 0 has Fourier number dt \\* rate = 11\\.2 "
               "erf.diffusive_dt_check=true erf.fixed_dt=0.2")
endif()

#=============================================================================
# Terrain-fitted momentum stresses (erf-model/ERF#4214)
#=============================================================================
# Steep ridge (h dx/dz about 20 in the first cells), 3 km grid, Smagorinsky2D + MRF.  With the
# projected horizontal stresses on K_v, as before #4214, anelastic runs on this deck fail late
# at every time step tried, from 5 s up: the anti-diffusion does not depend on dt.  With K_h on
# them and the implicit split exact (the u/v solves use the correction stress's h_zeta), the
# anelastic MidPoint run is stable to 20 s and fails at 25 s (step 95).  The test runs 1440
# steps of 15 s (6 h), a step below that edge, and must stay bounded; measured with erf_exec
# (Release, 2 ranks), the K_v form fails it at step 1028.  Anelastic on a stretched
# terrain-fitted mesh needs the FFT preconditioner, so CI's GitHub jobs (no FFT) do not run this
# test; the gtests cover the kernels there.
if(ERF_ENABLE_FFT)
add_test_terrain_stress_ridge(TerrainStress_Ridge_AnelasticMidPoint survive "plt01440"
    OPTIONS "erf.compressibility_type=Anelastic erf.use_fft=true erf.timestepping_type=MidPoint erf.fixed_dt=15 max_step=1440 erf.plot_int_1=1440"
    WMAX 5
    RUN_TIMEOUT 1800)
endif()

# erf.implicit_terrain_metric (opt-in) puts the compact K_h * M * d2/dz2 metric term into the
# implicit vertical solves.  Measured on this deck (Release, 2 ranks, 6 h): with
# erf.vert_implicit_fac = 1 1 1 the run without the option is stable to 25 s and fails from
# 30 s; with it, to 70 s, failing at 75 s (as a run without LES does).  The test runs the option
# at 50 s for 60 steps (fixed_mri_dt_ratio 30, as in the scans), well inside both edges, and the
# control without it at 50 s must fail (it does at step 2).
add_test_terrain_stress_ridge(TerrainStress_Ridge_ImplicitMetric survive "plt00060"
    OPTIONS "erf.implicit_terrain_metric=true erf.vert_implicit_fac=1 1 1 erf.fixed_dt=50 erf.fixed_mri_dt_ratio=30 max_step=60 erf.plot_int_1=60"
    CONTROL_OPTIONS "erf.vert_implicit_fac=1 1 1 erf.fixed_dt=50 erf.fixed_mri_dt_ratio=30 max_step=60 erf.plot_int_1=60"
    WMAX 15)
# A 3-D Witch-of-Agnesi hill (prob.dir = 2, slopes in x and y), 32 x 32 cells in four 16 x 16 boxes,
# so the stress loop runs on two tiles in y per box (TileNoZ tiles y by 8 on CPU; x is not tiled,
# so the x seam is covered by TerrainStress.TiledStressesMatchTheWholeBox only).  It exercises the
# S12/S21 projections, which the 2-D ridges leave at zero, and the K_h-weighted stress temporaries
# across tile edges.  With them sized on the nodal tile box the reads went past the arrays: a Debug
# build aborts on the bound check, while a Release run depends on stale memory (it failed at step 12
# in one run and finished in another; TerrainStress.TiledStressesMatchTheWholeBox catches it in
# both).  Measured (Release, 2 ranks, 6 h): stable to 30 s at the default vert_implicit_fac; the test
# runs 60 steps of 20 s.
add_test_terrain_stress_ridge(TerrainStress_Hill3D survive "plt00060"
    OPTIONS "geometry.prob_extent=96000 96000 12952.825935499923 amr.n_cell=32 32 40 amr.max_grid_size_y=16 prob.dir=2 erf.fixed_dt=20 erf.fixed_mri_dt_ratio=12 max_step=60 erf.plot_int_1=60"
    WMAX 5)
# At a small time step the option changes only the time discretization of the metric term: after
# 120 steps of 2.5 s, u and w differ by about 2e-4 and 4e-4, Kmh by 0.10 % and Kmv by 0.40 %
# (relative), and the two runs must still differ.  A split that removed one form and added another
# would differ by O(1).  At 5 s the time error of either run alone is about 2 % in Kmv (against a
# run at 1.25 s), so the two runs can differ by more than RTOL there for reasons that have nothing
# to do with the option: with erf.gradp_2nd_order_bndry = true they differ by 1.7 % in Kmv at 5 s,
# and by 0.46 % at 2.5 s.
# Double precision only: y_velocity is round-off (1e-13 here), which in single precision is far
# above ATOL in both runs and would make the comparison meaningless.
if(ERF_PRECISION STREQUAL "DOUBLE")
add_test_terrain_stress_ridge(TerrainStress_Ridge_ImplicitMetricAgree agree "plt00120"
    ON_OPTIONS "erf.implicit_terrain_metric=true erf.vert_implicit_fac=1 1 1 erf.fixed_dt=2.5 erf.fixed_mri_dt_ratio=4 max_step=120 erf.plot_int_1=120"
    OFF_OPTIONS "erf.vert_implicit_fac=1 1 1 erf.fixed_dt=2.5 erf.fixed_mri_dt_ratio=4 max_step=120 erf.plot_int_1=120"
    RTOL 0.01
    ATOL 1.e-9)
endif()

# erf.implicit_terrain_metric is checked at start-up and aborts naming itself.  add_test_abort
# runs through `sh -c ... | tee`, so these sit under the same guard as its other uses.
if(ERF_ENABLE_MPI AND NOT WIN32)
set(_tsr_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Terrain_Stress_Ridge)
add_test_abort(TerrainStress_Abort_MetricWithoutTerrain ${_tsr_dir} Terrain_Stress_Ridge.i
               "erf.implicit_terrain_metric = true requires a terrain-fitted mesh"
               "erf.terrain_type=None erf.grid_stretching_ratio=0 prob.custom_terrain_type=None erf.implicit_terrain_metric=true erf.vert_implicit_fac=1 1 1")
add_test_abort(TerrainStress_Abort_MetricExplicitStage ${_tsr_dir} Terrain_Stress_Ridge.i
               "erf.vert_implicit_fac is not positive in stage 3 at level 0"
               "erf.implicit_terrain_metric=true")
if(ERF_ENABLE_FFT)
add_test_abort(TerrainStress_Abort_MetricAnelasticMidPoint ${_tsr_dir} Terrain_Stress_Ridge.i
               "erf.vert_implicit_fac is not positive in stage 2 at level 0"
               "erf.compressibility_type=Anelastic erf.use_fft=true erf.timestepping_type=MidPoint erf.implicit_terrain_metric=true erf.vert_implicit_fac=1 1 1")
endif()
endif()

#=============================================================================
# Script-checked regression cases
#
# A deck in Exec/RegTests/<CASE_DIR> runs and its Python check script, whose
# exit code is the verdict, reads the plotfile. With REFERENCE_INPUT a second
# deck runs first (plotfile prefix ref_plt) and the check script gets both
# plotfiles, the tested one first. The check table is echoed into the ctest
# output, and the tail of the run log when a run itself fails.
#=============================================================================
function(add_test_checked TEST_NAME CASE_DIR INPUT_FILE NSTEPS CHECK_SCRIPT)
    set(options )
    set(oneValueArgs "REFERENCE_INPUT")
    set(multiValueArgs )
    cmake_parse_arguments(ADD_TEST_CHECKED "${options}" "${oneValueArgs}"
        "${multiValueArgs}" ${ARGN})

    set(CURRENT_TEST_SOURCE_DIR ${PROJECT_SOURCE_DIR}/Exec/RegTests/${CASE_DIR})
    set(CURRENT_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${CURRENT_TEST_BINARY_DIR})
    file(GLOB TEST_FILES "${CURRENT_TEST_SOURCE_DIR}/*")
    file(COPY ${TEST_FILES} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")
    file(COPY ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION "${CURRENT_TEST_BINARY_DIR}/")

    if(ERF_ENABLE_MPI)
        set(NP ${ERF_TEST_NRANKS})
        set(MPI_COMMANDS "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} ${NP} ${MPIEXEC_PREFLAGS}")
    else()
        set(NP 1)
        unset(MPI_COMMANDS)
    endif()

    resolve_test_exe("" "erf_exec" TEST_EXE)

    # plotfile names carry the step number padded to five digits
    set(_step "0000${NSTEPS}")
    string(LENGTH "${_step}" _len)
    math(EXPR _start "${_len} - 5")
    string(SUBSTRING "${_step}" ${_start} 5 _step)

    set(RUNTIME_OPTIONS "max_step=${NSTEPS} erf.plot_int_1=${NSTEPS} erf.check_int=-1")
    set(test_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log")
    set(check_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.check.log")
    set(run_test "( ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_FILE} ${RUNTIME_OPTIONS} erf.plot_file_1=plt > ${test_log} 2>&1 || ( tail -n 60 ${test_log} && false ) )")
    set(check_args "${CURRENT_TEST_BINARY_DIR}/plt${_step}")
    if(NOT "${ADD_TEST_CHECKED_REFERENCE_INPUT}" STREQUAL "")
        set(ref_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.reference.log")
        set(run_ref "( ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${ADD_TEST_CHECKED_REFERENCE_INPUT} ${RUNTIME_OPTIONS} erf.plot_file_1=ref_plt > ${ref_log} 2>&1 || ( tail -n 60 ${ref_log} && false ) )")
        set(run_test "${run_ref} && ${run_test}")
        set(check_args "${check_args} ${CURRENT_TEST_BINARY_DIR}/ref_plt${_step}")
    endif()
    # remove the plotfiles of an earlier pass first, so a run that ends before
    # NSTEPS cannot be checked against them
    set(test_command sh -c "rm -rf ${check_args} && ${run_test} && rm -f ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED && ( ${ERF_RANS_PYTHON} ${CURRENT_TEST_BINARY_DIR}/${CHECK_SCRIPT} ${check_args} > ${check_log} 2>&1 || touch ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED ) && cat ${check_log} && test ! -f ${CURRENT_TEST_BINARY_DIR}/CHECK_FAILED")

    add_test(NAME ${TEST_NAME} COMMAND ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 900
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;anelastic"
        ATTACHED_FILES_ON_FAIL "${test_log};${check_log}"
    )
endfunction(add_test_checked)

# ABL warm bubble (prob.bubble_*) and the bulk_coeff surface layer with an imposed
# heat flux (erf.most.surf_temp_flux), checked against closed forms on a stretched
# mesh (Exec/RegTests/ABLWarmBubble). The anelastic deck uses the FFT solve.
if(ERF_ENABLE_MPI AND NOT WIN32)
    add_test_checked(ABLWarmBubble ABLWarmBubble inputs 10 check_warm_bubble.py)
    set_tests_properties(ABLWarmBubble PROPERTIES LABELS "regression")
    if(ERF_ENABLE_FFT)
        add_test_checked(ABLWarmBubble_Anelastic ABLWarmBubble inputs_anelastic 10 check_warm_bubble.py)
    endif()
endif()
# the checker's own pass/fail logic on synthetic fields: it must fail the
# fixed-density bubble, the uniform-height bubble and the ignored flux. Pure Python.
add_test(ABLWarmBubble_checker_SelfTest ${ERF_RANS_PYTHON}
    ${PROJECT_SOURCE_DIR}/Exec/RegTests/ABLWarmBubble/check_warm_bubble.py --self-test)
set_tests_properties(ABLWarmBubble_checker_SelfTest
    PROPERTIES
    TIMEOUT 60
    PROCESSORS 1
    LABELS "unit")
# start-up checks of the bubble keys (add_test_abort runs through `sh -c ... | tee`)
if(ERF_ENABLE_MPI AND NOT WIN32)
add_test_abort(ABLWarmBubble_BadRadius_abort ${PROJECT_SOURCE_DIR}/Exec/RegTests/ABLWarmBubble inputs
    "needs positive, finite prob.bubble_x_r" "prob.bubble_z_r=0")
add_test_abort(ABLWarmBubble_KeysWithoutDT_abort ${PROJECT_SOURCE_DIR}/Exec/RegTests/ABLWarmBubble inputs_keys_without_dT
    "are set but prob.bubble_dT is not" "")
endif()

# surface_layer.flux_type = bulk_coeff with an imposed heat flux (erf.most.surf_temp_flux):
# the run says it imposes the flux, and the inputs it contradicts stop it at start-up. The
# deck's surface layer is switched to bulk_coeff by the options.
if(ERF_ENABLE_MPI AND NOT WIN32)
set(_bcf_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Terrain_Stress_Ridge)
set(_bcf_opts "erf.surface_layer.flux_type=bulk_coeff erf.most.Cd=0.0015 erf.most.Cq=0.0015 erf.most.pot_surf_temp=300 erf.most.surf_moist=0 erf.most.surf_temp_flux=0.05")
# add_test_abort passes on the message; this one checks the start-up line of the imposed flux
add_test_abort(BulkCoeffFlux_Imposed ${_bcf_dir} Terrain_Stress_Ridge.i
               "with an imposed surface heat flux most.surf_temp_flux = 0.05 K m/s"
               "${_bcf_opts}")
add_test_abort(BulkCoeffFlux_SfcSst_abort ${_bcf_dir} Terrain_Stress_Ridge.i
               "cannot be combined with most.use_sfc_fluxes or most.use_sfc_sst"
               "${_bcf_opts} erf.most.use_sfc_sst=1")
add_test_abort(BulkCoeffFlux_NonFinite_abort ${_bcf_dir} Terrain_Stress_Ridge.i
               "must be a finite number"
               "${_bcf_opts} erf.most.surf_temp_flux=nan")
add_test_abort(BulkCoeffFlux_HeatingRate_abort ${_bcf_dir} Terrain_Stress_Ridge.i
               "may not be combined with erf.most.surf_heating_rate"
               "${_bcf_opts} erf.most.surf_heating_rate=2")
endif()

# A build without the fire or the dust coupling refuses a fire or dust deck instead
# of running it as plain ERF. Their own tests live with the engines and models that
# use them (erf-model/FLARE); ERF builds neither coupling in its tests.
if(ERF_ENABLE_MPI AND NOT WIN32)
set(_coupling_abort_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Terrain_Stress_Ridge)
if(NOT ERF_ENABLE_FIRE)
add_test_abort(Fire_Abort_BuiltWithoutFire ${_coupling_abort_dir} Terrain_Stress_Ridge.i
               "erf.fire.enable = true but this executable was built without the fire coupling"
               "erf.fire.enable=true")
endif()
if(NOT ERF_ENABLE_DUST)
add_test_abort(Dust_Abort_BuiltWithoutDust ${_coupling_abort_dir} Terrain_Stress_Ridge.i
               "erf.dust.enable = true but this executable was built without the dust coupling"
               "erf.dust.enable=true")
endif()
if(NOT ERF_ENABLE_FLOOD)
add_test_abort(Flood_Abort_BuiltWithoutFlood ${_coupling_abort_dir} Terrain_Stress_Ridge.i
               "erf.flood.enable = true but this executable was built without the flood coupling"
               "erf.flood.enable=true")
endif()
endif()

# The flood coupling (erf.flood.*, Source/FloodCoupling) with the example flood engine
# directory (Tests/FloodEngineExample) compiled in: Kessler rain for 60 s (120 steps of
# 0.5 s) in a laterally periodic layer, made to vary about threefold over the columns by
# a cool bubble off the center, on 2 ranks with erf.flood.grid_ratio = 2. The example
# engine keeps all the water that falls, so on every flood cell its depth times 1000 kg/m3
# must equal the surface rain accumulated in the column above it (check_depth.py, 1e-9
# relative); a flood cell that read another column would fail. The ERF plotfile carries
# flood_depth; a restart from the mid-run checkpoint reproduces both plotfiles exactly; a
# restart onto another grid ratio stops. _SpinUp restarts a flood run from an
# atmosphere-only checkpoint: the engine starts empty at t = 30 s and must hold the rain of
# the second half only. _FinerLevel puts the flood grid on a static level-1 box over 400 to
# 1200 m (an offset region, columns from (8, 8) of level 1).
set(_fex_src ${CMAKE_CURRENT_SOURCE_DIR}/FloodEngineExample)
get_filename_component(_fex_src_abs "${_fex_src}" ABSOLUTE)
set(_fex_in_build FALSE)
foreach(_d IN LISTS ERF_FLOOD_ENGINE_DIRS)
  get_filename_component(_d_abs "${_d}" ABSOLUTE)
  if(_d_abs STREQUAL _fex_src_abs)
    set(_fex_in_build TRUE)
  endif()
endforeach()
if(ERF_ENABLE_MPI AND NOT WIN32 AND ERF_ENABLE_FLOOD AND _fex_in_build)
  set(_fex_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
  resolve_test_exe("" "erf_exec" _fex_exe)
  if(FCOMPARE_EXE AND Python3_EXECUTABLE AND ERF_PRECISION STREQUAL "DOUBLE")
    set(_fex_check "${Python3_EXECUTABLE} check_depth.py --ratio 2")

    set(_fex_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Flood_ExampleEngine)
    file(MAKE_DIRECTORY ${_fex_dir})
    file(COPY ${_fex_src}/inputs_flood_example ${_fex_src}/sounding_moist ${_fex_src}/check_depth.py ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION ${_fex_dir})
    set(_fex_cmd
        "rm -rf plt* chk0* rst bad"
        "${_fex_mpi} ${_fex_exe} inputs_flood_example amrex.call_addr2line=0 > straight.log 2>&1"
        "grep -q flood_depth plt00120/Header"
        "grep -q '\\[FLOOD\\] Flood grid on level 0 of 0-0: x 0 to 1600 m, y 0 to 1600 m, 32 x 32 flood cells of 50 x 50 m' straight.log"
        "${_fex_check} --flood plt_flood_00120 --rain plt2d00120 > check.txt"
        "mkdir rst && cd rst"
        "${_fex_mpi} ${_fex_exe} ../inputs_flood_example erf.input_sounding_file=../sounding_moist erf.restart=../chk00060 erf.check_int=-1 amrex.call_addr2line=0 > ../restart.log 2>&1"
        "cd .."
        "${FCOMPARE_EXE} -r 0 --abs_tol 0 plt00120 rst/plt00120"
        "${FCOMPARE_EXE} -r 0 --abs_tol 0 plt_flood_00120 rst/plt_flood_00120"
        "mkdir bad && cd bad"
        "! ${_fex_mpi} ${_fex_exe} ../inputs_flood_example erf.input_sounding_file=../sounding_moist erf.restart=../chk00060 erf.check_int=-1 erf.flood.grid_ratio=1 amrex.call_addr2line=0 > ../mismatch.log 2>&1"
        "cd .."
        "grep -q 'with erf.flood.grid_ratio = 2 over the columns' mismatch.log")
    list(JOIN _fex_cmd " && " _fex_cmd)
    add_test(NAME Flood_ExampleEngine COMMAND sh -c "${_fex_cmd}" WORKING_DIRECTORY ${_fex_dir})
    set_tests_properties(Flood_ExampleEngine PROPERTIES
        LABELS "regression;flood" TIMEOUT 600 PROCESSORS 2
        ATTACHED_FILES_ON_FAIL "${_fex_dir}/straight.log;${_fex_dir}/check.txt;${_fex_dir}/restart.log;${_fex_dir}/mismatch.log")

    set(_fex_su_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Flood_ExampleEngine_SpinUp)
    file(MAKE_DIRECTORY ${_fex_su_dir})
    file(COPY ${_fex_src}/inputs_flood_example ${_fex_src}/sounding_moist ${_fex_src}/check_depth.py ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION ${_fex_su_dir})
    set(_fex_su_cmd
        "rm -rf plt* chk0*"
        "${_fex_mpi} ${_fex_exe} inputs_flood_example max_step=60 erf.flood.enable=false erf.plot_vars_1=density erf.plot2d_int_1=60 amrex.call_addr2line=0 > spinup.log 2>&1"
        "${_fex_mpi} ${_fex_exe} inputs_flood_example erf.restart=chk00060 erf.check_int=-1 amrex.call_addr2line=0 > flood.log 2>&1"
        "grep -q 'The checkpoint holds no flood state' flood.log"
        "${_fex_check} --flood plt_flood_00120 --rain plt2d00120 --rain0 plt2d00060 > check.txt")
    list(JOIN _fex_su_cmd " && " _fex_su_cmd)
    add_test(NAME Flood_ExampleEngine_SpinUp COMMAND sh -c "${_fex_su_cmd}" WORKING_DIRECTORY ${_fex_su_dir})
    set_tests_properties(Flood_ExampleEngine_SpinUp PROPERTIES
        LABELS "regression;flood" TIMEOUT 600 PROCESSORS 2
        ATTACHED_FILES_ON_FAIL "${_fex_su_dir}/spinup.log;${_fex_su_dir}/flood.log;${_fex_su_dir}/check.txt")

    set(_fex_fl_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Flood_ExampleEngine_FinerLevel)
    file(MAKE_DIRECTORY ${_fex_fl_dir})
    file(COPY ${_fex_src}/inputs_flood_example ${_fex_src}/sounding_moist ${_fex_src}/check_depth.py ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION ${_fex_fl_dir})
    set(_fex_fl_cmd
        "rm -rf plt* chk0*"
        "${_fex_mpi} ${_fex_exe} inputs_flood_example amr.max_level=1 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo=400 400 0 erf.box1.in_box_hi=1200 1200 1024 erf.check_int=-1 amrex.call_addr2line=0 > run.log 2>&1"
        "grep -q '\\[FLOOD\\] Flood grid on level 1 of 0-1: x 400 to 1200 m, y 400 to 1200 m, 32 x 32 flood cells of 25 x 25 m' run.log"
        "${_fex_check} --flood plt_flood_00120 --rain plt2d00120 --level 1 > check.txt")
    list(JOIN _fex_fl_cmd " && " _fex_fl_cmd)
    add_test(NAME Flood_ExampleEngine_FinerLevel COMMAND sh -c "${_fex_fl_cmd}" WORKING_DIRECTORY ${_fex_fl_dir})
    set_tests_properties(Flood_ExampleEngine_FinerLevel PROPERTIES
        LABELS "regression;flood" TIMEOUT 600 PROCESSORS 2
        ATTACHED_FILES_ON_FAIL "${_fex_fl_dir}/run.log;${_fex_fl_dir}/check.txt")

    # _UnderFinerLevel: the flood on level 0 under the same level-1 box. ERF averages the
    # level-1 accumulators down after the flood's step, and the flood takes that correction
    # in its next step; the checkpoint keeps the flood's precipitation reference, so a
    # restart from the mid-run checkpoint reproduces both plotfiles exactly. Without the
    # saved reference the restarted depth differs by about 1e-3 relative under the box.
    set(_fex_uf_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Flood_ExampleEngine_UnderFinerLevel)
    file(MAKE_DIRECTORY ${_fex_uf_dir})
    file(COPY ${_fex_src}/inputs_flood_example ${_fex_src}/sounding_moist DESTINATION ${_fex_uf_dir})
    set(_fex_uf_opts "amr.max_level=1 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo=400 400 0 erf.box1.in_box_hi=1200 1200 1024 erf.flood.anchor_level=0")
    set(_fex_uf_cmd
        "rm -rf plt* chk0* rst"
        "${_fex_mpi} ${_fex_exe} inputs_flood_example ${_fex_uf_opts} amrex.call_addr2line=0 > straight.log 2>&1"
        "grep -q '\\[FLOOD\\] Flood grid on level 0 of 0-1: x 0 to 1600 m, y 0 to 1600 m, 32 x 32 flood cells of 50 x 50 m' straight.log"
        "mkdir rst && cd rst"
        "${_fex_mpi} ${_fex_exe} ../inputs_flood_example erf.input_sounding_file=../sounding_moist ${_fex_uf_opts} erf.restart=../chk00060 erf.check_int=-1 amrex.call_addr2line=0 > ../restart.log 2>&1"
        "cd .."
        "${FCOMPARE_EXE} -r 0 --abs_tol 0 plt00120 rst/plt00120"
        "${FCOMPARE_EXE} -r 0 --abs_tol 0 plt_flood_00120 rst/plt_flood_00120")
    list(JOIN _fex_uf_cmd " && " _fex_uf_cmd)
    add_test(NAME Flood_ExampleEngine_UnderFinerLevel COMMAND sh -c "${_fex_uf_cmd}" WORKING_DIRECTORY ${_fex_uf_dir})
    set_tests_properties(Flood_ExampleEngine_UnderFinerLevel PROPERTIES
        LABELS "regression;flood" TIMEOUT 600 PROCESSORS 2
        ATTACHED_FILES_ON_FAIL "${_fex_uf_dir}/straight.log;${_fex_uf_dir}/restart.log")

    # _SurfacePressure: with flood.example.surface_pressure = 1 the engine asks for the
    # surface pressure (FloodForcing::surface_pressure_k0) and puts the last step's in the
    # ERF plotfile as flood_surface_pressure. After 20 steps it must equal ERF's surf_pres
    # of the 2D plotfile on every column, exactly (check_pressure.py): on the flat mesh,
    # over a 60 m Cos4Hill on a terrain-fitted mesh (the pressure then spans about 900 Pa),
    # and with the flood on a level-1 box over the hill. On level 1 the average-down after
    # the step multiplies the fine state by detJ / (m_x m_y) and later by the separately rounded
    # reciprocal, in place, which moves it by
    # a few units in the last place after the engine was handed the pressure, so that case
    # is checked to 1e-14 relative.
    set(_fex_sp_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Flood_ExampleEngine_SurfacePressure)
    file(MAKE_DIRECTORY ${_fex_sp_dir})
    file(COPY ${_fex_src}/inputs_flood_example ${_fex_src}/sounding_moist ${_fex_src}/check_pressure.py ${PROJECT_SOURCE_DIR}/Exec/Tools/erf_plotfile.py DESTINATION ${_fex_sp_dir})
    set(_fex_sp_opts "max_step=20 erf.check_int=-1 erf.plot_int_1=20 erf.plot2d_int_1=20 erf.plot_vars_1=density flood_surface_pressure erf.plot2d_vars_1=surf_pres flood.example.surface_pressure=1 amrex.call_addr2line=0")
    set(_fex_sp_hill "erf.terrain_type=StaticFittedMesh erf.terrain_smoothing=0 prob.custom_terrain_type=Cos4Hill prob.hmax=60 prob.L=300")
    set(_fex_sp_cmd
        "rm -rf flat hill fine && mkdir flat hill fine"
        "cd flat && ${_fex_mpi} ${_fex_exe} ../inputs_flood_example erf.input_sounding_file=../sounding_moist ${_fex_sp_opts} > run.log 2>&1 && cd .."
        "${Python3_EXECUTABLE} check_pressure.py --plt flat/plt00020 --plt2d flat/plt2d00020 --flood flat/plt_flood_00000 --min-spread 10 > flat.txt"
        "cd hill && ${_fex_mpi} ${_fex_exe} ../inputs_flood_example erf.input_sounding_file=../sounding_moist ${_fex_sp_opts} ${_fex_sp_hill} > run.log 2>&1 && cd .."
        "${Python3_EXECUTABLE} check_pressure.py --plt hill/plt00020 --plt2d hill/plt2d00020 --flood hill/plt_flood_00000 --min-spread 500 > hill.txt"
        "cd fine && ${_fex_mpi} ${_fex_exe} ../inputs_flood_example erf.input_sounding_file=../sounding_moist ${_fex_sp_opts} ${_fex_sp_hill} amr.max_level=1 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo=400 400 0 erf.box1.in_box_hi=1200 1200 1024 > run.log 2>&1 && cd .."
        "${Python3_EXECUTABLE} check_pressure.py --plt fine/plt00020 --plt2d fine/plt2d00020 --flood fine/plt_flood_00000 --level 1 --min-spread 100 --rtol 1e-14 > fine.txt")
    list(JOIN _fex_sp_cmd " && " _fex_sp_cmd)
    add_test(NAME Flood_ExampleEngine_SurfacePressure COMMAND sh -c "${_fex_sp_cmd}" WORKING_DIRECTORY ${_fex_sp_dir})
    set_tests_properties(Flood_ExampleEngine_SurfacePressure PROPERTIES
        LABELS "regression;flood" TIMEOUT 600 PROCESSORS 2
        ATTACHED_FILES_ON_FAIL "${_fex_sp_dir}/flat/run.log;${_fex_sp_dir}/hill/run.log;${_fex_sp_dir}/fine/run.log;${_fex_sp_dir}/flat.txt;${_fex_sp_dir}/hill.txt;${_fex_sp_dir}/fine.txt")
  endif()

  # Start-up refusals, each naming the input to change
  add_test_abort(Flood_Abort_NoPrecipitationSource ${_fex_src} inputs_flood_example
                 "erf.moisture_model = .SatAdj. provides none"
                 "erf.moisture_model=SatAdj")
  add_test_abort(Flood_Abort_SplitInZ ${_fex_src} inputs_flood_example
                 "must span the level's full height"
                 "amr.no_box_split_dir=-1 amr.max_grid_size=8 16 16 erf.timestepping_type=RK3_NoSubstepping erf.vert_implicit_fac=0 0 0")
  add_test_abort(Flood_Abort_AnchorAboveFinest ${_fex_src} inputs_flood_example
                 "erf.flood.anchor_level = 1 is above the finest level of this run"
                 "erf.flood.anchor_level=1")
  add_test_abort(Flood_Abort_Regridding ${_fex_src} inputs_flood_example
                 "erf.regrid_int = 2 regrids it"
                 "amr.max_level=1 erf.regrid_int=2 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo=400 400 0 erf.box1.in_box_hi=1200 1200 1024")
  add_test_abort(Flood_Abort_GridRatio ${_fex_src} inputs_flood_example
                 "erf.flood.grid_ratio must be >= 1, got 0"
                 "erf.flood.grid_ratio=0")
  add_test_abort(Flood_Abort_ExampleSurfacePressure ${_fex_src} inputs_flood_example
                 "flood.example.surface_pressure = 2 must be 0 or 1"
                 "flood.example.surface_pressure=2")
endif()

# The structure coupling (erf.structures.model, Source/MovingBodies/Coupling) with the
# example model directory (Tests/StructureModelExample) compiled in: one point pushes
# on still air in a periodic box with 50 N along x. With no friction or gravity, the
# volume integral of x_velocity at t = 4 s is F t / rho_0 = 200 m^4/s (rho_0 = 1, and
# the density stays 1 to 6e-9 at these speeds), checked to 1e-5 relative
# (fvolumesum prints 10 significant digits); the model's fields reach the
# ERF plotfile; and a restart from the mid-run checkpoint reproduces the final
# plotfile exactly, and the model's checkpointed impulse (50 N for 4 s = 200 N s) is the
# same in both logs. Without a fire the model gets no fire view (StructureStep::fire is
# nullptr), so it prints no fire line.
set(_smx_src ${CMAKE_CURRENT_SOURCE_DIR}/StructureModelExample)
get_filename_component(_smx_src_abs "${_smx_src}" ABSOLUTE)
set(_smx_in_build FALSE)
foreach(_d IN LISTS ERF_STRUCTURE_MODEL_DIRS)
  get_filename_component(_d_abs "${_d}" ABSOLUTE)
  if(_d_abs STREQUAL _smx_src_abs)
    set(_smx_in_build TRUE)
  endif()
endforeach()
# A refined level 1 with the model on level 0 (the box indices are level-1 cells of 12.5 m).
# Where level 1 covers the point (100 m to 300 m) the averaging down would remove the force:
# with the check disabled the momentum integral at t = 4 s is 41.8 m^4/s instead of 200, so
# the run must stop. Where level 1 covers only the lowest 50 m, below the kernel's reach
# (50 m to 350 m), it must run.
set(_smx_finer "amr.max_level=1 structure.example.level=0 erf.refinement_indicators=box1 erf.box1.max_level=1")
if(ERF_ENABLE_MPI AND NOT WIN32)   # the launchers below run through sh -c, as the fire tests do
  if(ERF_ENABLE_MOVING_BODIES)
    if(_smx_in_build)
      set(_smx_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
      resolve_test_exe("" "erf_exec" _smx_exe)
      if(ERF_ENABLE_FCOMPARE AND ERF_PRECISION STREQUAL "DOUBLE")
        set(_smx_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_ExampleModel)
        file(MAKE_DIRECTORY ${_smx_dir})
        file(COPY ${_smx_src}/inputs_structure_example DESTINATION ${_smx_dir})
        get_filename_component(_smx_tools "${FCOMPARE_EXE}" DIRECTORY)
        get_filename_component(_smx_fcmp_name "${FCOMPARE_EXE}" NAME)
        string(REPLACE "fcompare" "fvolumesum" _smx_fvs_name "${_smx_fcmp_name}")
        set(_smx_fvs "${_smx_tools}/${_smx_fvs_name}")
        add_test(NAME Structures_ExampleModel
                 COMMAND sh -c "rm -rf plt0* chk0* rst && ${_smx_mpi} ${_smx_exe} inputs_structure_example amrex.call_addr2line=0 > straight.log 2>&1 && grep -q structure_example_fx plt00016/Header && ${_smx_fvs} -v x_velocity plt00016 > momentum.txt && awk 'BEGIN { ok = 0 } /integral of x_velocity/ { v = $NF; d = v - 200.0; if (d < 0) d = -d; print \"integral of x_velocity = \" v \", expected 200\"; ok = (d < 1.0e-5 * 200.0) } END { exit !ok }' momentum.txt && grep -q 't = 4 impulse_x = 200 ' straight.log && grep -q 'structure example: finished at t = 4 after 16 steps of this run' straight.log && ! grep -q 'structure example fire' straight.log && mkdir rst && cd rst && ${_smx_mpi} ${_smx_exe} ../inputs_structure_example erf.restart=../chk00008 erf.check_int=-1 amrex.call_addr2line=0 > ../restart.log 2>&1 && cd .. && grep -q 't = 4 impulse_x = 200 ' restart.log && grep -q 'structure example: level 0 steps with 0.25 s, the run stops at t = 1000000000 s or after level-0 step 16, fully compressible: yes' restart.log && grep -q 'structure example: finished at t = 4 after 8 steps of this run' restart.log && ${FCOMPARE_EXE} -r 0 --abs_tol 0 plt00016 rst/plt00016"
                 WORKING_DIRECTORY ${_smx_dir})
        set_tests_properties(Structures_ExampleModel PROPERTIES
            LABELS "regression;structures" TIMEOUT 600 PROCESSORS 2
            ATTACHED_FILES_ON_FAIL "${_smx_dir}/straight.log;${_smx_dir}/momentum.txt;${_smx_dir}/restart.log")
        # The composite momentum budget across coarse/fine faces, with the model on a level 1 of
        # ratio 2 under two-way coupling, where the fine level advances the momentum on its x- and
        # y- coarse/fine faces itself (ERF_CFFineMomentum.cpp): the composite integral of
        # x_velocity at t = 4 s is F t / rho_0 = 200 m^4/s to 1e-6 relative, for a patch with
        # faces normal to the force and for a cube (it is 1e-9).  That takes the fine faces to
        # apply the pressure of the coarse cell outside them as the coarse level applied it in its
        # substeps; interpolated to the fine substep times it is -1.3e-3 and -7.2e-4, and the
        # coarse-owned faces without a momentum reflux gave +3e-3 and +1.1e-2.  A restart from the
        # mid-run checkpoint reproduces the final plotfile exactly (cf_momentum_budget.sh)
        set(_smx_mb_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_ExampleModel_CFMomentumBudget)
        file(MAKE_DIRECTORY ${_smx_mb_dir})
        file(COPY ${_smx_src}/inputs_structure_example ${_smx_src}/cf_momentum_budget.sh
             DESTINATION ${_smx_mb_dir})
        add_test(NAME Structures_ExampleModel_CFMomentumBudget
                 COMMAND sh cf_momentum_budget.sh "${_smx_mpi}" "${_smx_exe}" "${_smx_fvs}" "${FCOMPARE_EXE}" 1.0e-6
                 WORKING_DIRECTORY ${_smx_mb_dir})
        set_tests_properties(Structures_ExampleModel_CFMomentumBudget PROPERTIES
            LABELS "regression;structures" TIMEOUT 1200 PROCESSORS 2
            ATTACHED_FILES_ON_FAIL "${_smx_mb_dir}/normal/run.log;${_smx_mb_dir}/normal/restart.log;${_smx_mb_dir}/cube/run.log;${_smx_mb_dir}/cube/restart.log")
        # The same budget with a level without acoustic substeps (dt = 0.025 s, 160 steps, for
        # the acoustic CFL): on level 0, on level 1, and on both.  On its last RK stage the fine
        # level applies the coarse pressure as the coarse level applied it -- the pressure of the
        # stage state of a coarse level without substeps, the mean of the coarse substeps' over
        # the step of a fine level without them (cf_fine_momentum_gradp).  The budget is 1e-9;
        # interpolating the coarse pressure in time gave -5.1e-5, +1.3e-4 and -6.6e-4
        foreach(_ts "NoSubstepping_ImplicitSubstep" "ImplicitSubstep_NoSubstepping" "NoSubstepping_NoSubstepping")
          string(REPLACE "_" ";" _ts_l "${_ts}")
          list(GET _ts_l 0 _ts0)
          list(GET _ts_l 1 _ts1)
          set(_smx_ts_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_ExampleModel_CFMomentumBudget_${_ts})
          file(MAKE_DIRECTORY ${_smx_ts_dir})
          file(COPY ${_smx_src}/inputs_structure_example ${_smx_src}/cf_momentum_budget.sh
               DESTINATION ${_smx_ts_dir})
          add_test(NAME Structures_ExampleModel_CFMomentumBudget_${_ts}
                   COMMAND sh cf_momentum_budget.sh "${_smx_mpi}" "${_smx_exe}" "${_smx_fvs}" "${FCOMPARE_EXE}" 1.0e-6
                           "erf.fixed_dt=0.025 'erf.timestepping_type=RK3_${_ts0} RK3_${_ts1}'" 160
                   WORKING_DIRECTORY ${_smx_ts_dir})
          set_tests_properties(Structures_ExampleModel_CFMomentumBudget_${_ts} PROPERTIES
              LABELS "regression;structures" TIMEOUT 1800 PROCESSORS 2
              ATTACHED_FILES_ON_FAIL "${_smx_ts_dir}/normal/run.log;${_smx_ts_dir}/normal/restart.log;${_smx_ts_dir}/cube/run.log;${_smx_ts_dir}/cube/restart.log")
        endforeach()
        # The model's heat (StructureModel::add_heat_sources): structure.example.heat = 1e6 kg K/s of
        # rho theta. In the closed box (periodic sides, slip walls, no diffusion) the integral of rho
        # theta, which ERF prints with every digit each step (erf.sum_interval = 1, erf.v = 1), grows
        # by 1e6 times 4 s, to 1e-9 of that (the sum, 1.92e10, carries round-off of about 1e-6);
        # without the call it does not grow at all. A restart from step 8 must reproduce the final
        # plotfile at zero tolerance.
        set(_smx_h_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_ExampleModel_Heat)
        file(MAKE_DIRECTORY ${_smx_h_dir})
        file(COPY ${_smx_src}/inputs_structure_example DESTINATION ${_smx_h_dir})
        set(_smx_h_opt "structure.example.heat=1.0e6 erf.sum_interval=1 erf.v=1 erf.plot_vars_1=density theta x_velocity y_velocity z_velocity structure_example_fx structure_example_fy structure_example_fz amrex.call_addr2line=0")
        add_test(NAME Structures_ExampleModel_Heat
                 COMMAND sh -c "rm -rf plt0* chk0* rst && ${_smx_mpi} ${_smx_exe} inputs_structure_example ${_smx_h_opt} > straight.log 2>&1 && awk -v heat=1.0e6 -v tol=1.0e-9 -f ${_smx_src_abs}/check_heat_increase.awk straight.log && mkdir rst && cd rst && ${_smx_mpi} ${_smx_exe} ../inputs_structure_example ${_smx_h_opt} erf.restart=../chk00008 erf.check_int=-1 > ../restart.log 2>&1 && cd .. && ${FCOMPARE_EXE} -r 0 --abs_tol 0 plt00016 rst/plt00016"
                 WORKING_DIRECTORY ${_smx_h_dir})
        set_tests_properties(Structures_ExampleModel_Heat PROPERTIES
            LABELS "regression;structures" TIMEOUT 600 PROCESSORS 2
            ATTACHED_FILES_ON_FAIL "${_smx_h_dir}/straight.log;${_smx_h_dir}/restart.log")
      endif()
      if(ERF_PRECISION STREQUAL "DOUBLE")   # no fcompare needed
        # The radiation view (StructureStep::radiation): with the two-stream radiation and the sun
        # fixed at 60 degrees the model must be handed 1361 x 0.5 = 680.5 W/m2 through the top of
        # the model from its second step on, nothing on the first step of a run or of a restart,
        # and nothing with erf.radiation_model = Simple or without radiation (radiation_view.sh).
        # In double precision: the ground value is pinned to 1e-6 after 16 layers
        set(_smx_rv_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_ExampleModel_RadiationView)
        file(MAKE_DIRECTORY ${_smx_rv_dir})
        file(COPY ${_smx_src}/inputs_structure_example ${_smx_src}/radiation_view.sh DESTINATION ${_smx_rv_dir})
        add_test(NAME Structures_ExampleModel_RadiationView
                 COMMAND sh radiation_view.sh "${_smx_mpi}" "${_smx_exe}"
                 WORKING_DIRECTORY ${_smx_rv_dir})
        set_tests_properties(Structures_ExampleModel_RadiationView PROPERTIES
            LABELS "regression;structures" TIMEOUT 600 PROCESSORS 2
            ATTACHED_FILES_ON_FAIL "${_smx_rv_dir}/run.log;${_smx_rv_dir}/restart.log;${_smx_rv_dir}/simple.log;${_smx_rv_dir}/none.log;${_smx_rv_dir}/nosw.log")
      endif()
      set(_smx_fe_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_ExampleModel_FinerLevelElsewhere)
      file(MAKE_DIRECTORY ${_smx_fe_dir})
      file(COPY ${_smx_src}/inputs_structure_example DESTINATION ${_smx_fe_dir})
      add_test(NAME Structures_ExampleModel_FinerLevelElsewhere
               COMMAND sh -c "${_smx_mpi} ${_smx_exe} inputs_structure_example max_step=2 erf.plot_int_1=-1 erf.check_int=-1 amrex.call_addr2line=0 ${_smx_finer} erf.box1.in_box_lo_indices=0 0 0 erf.box1.in_box_hi_indices=31 31 3 > run.log 2>&1 && grep -q 'structure example: t = 0.5 ' run.log"
               WORKING_DIRECTORY ${_smx_fe_dir})
      set_tests_properties(Structures_ExampleModel_FinerLevelElsewhere PROPERTIES
          LABELS "regression;structures" TIMEOUT 600 PROCESSORS 2
          ATTACHED_FILES_ON_FAIL "${_smx_fe_dir}/run.log")
      # What the model is told at initialize() and that finalize() runs once (StructureInit, finalize()).
      # Runs of 2 level-0 steps of 0.25 s: one level; level 1 everywhere with dt_ref_ratio 2 and the
      # model on level 1 (0.125 s, 4 steps); stop_datetime 1 s after start_datetime, where stop_time and
      # start_time are seconds since 1970, so the model must see 1 s, with max_step = -1 (no limit, the
      # largest int); Anelastic (not fully compressible); Anelastic on level 0 with FullyCompressible on
      # level 1 (fully compressible on a finer level); FullyCompressible with RK3_NoSubstepping (still
      # fully compressible: the field names the solver); and a deck without stop_time and erf.fixed_dt
      # (no fixed step: not positive; no stop time: the largest double). The last two take 0 steps.
      # The one-level run writes chk00002; a restart from it at max_step = 2 takes no step and must
      # report the checkpoint's time at finalize().
      set(_smx_ri_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_ExampleModel_RunInfo)
      file(MAKE_DIRECTORY ${_smx_ri_dir})
      file(COPY ${_smx_src}/inputs_structure_example ${_smx_src}/inputs_structure_example_dates
                ${_smx_src}/inputs_structure_example_defaults DESTINATION ${_smx_ri_dir})
      set(_smx_ri_run "${_smx_mpi} ${_smx_exe}")
      set(_smx_ri_opt "erf.plot_int_1=-1 erf.check_int=-1 amrex.call_addr2line=0")
      set(_smx_ri_two "amr.max_level=1 erf.dt_ref_ratio=2 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo_indices=0 0 0")
      set(_smx_ri_init "structure example: level")
      set(_smx_ri_cmd
          "rm -rf chk0*"
          "${_smx_ri_run} inputs_structure_example max_step=2 erf.plot_int_1=-1 erf.check_int=2 amrex.call_addr2line=0 > one.log 2>&1"
          "grep -q '${_smx_ri_init} 0 steps with 0.25 s, the run stops at t = 1000000000 s or after level-0 step 2, fully compressible: yes' one.log"
          "grep -q 'structure example: finished at t = 0.5 after 2 steps of this run' one.log"
          "${_smx_ri_run} inputs_structure_example max_step=2 erf.restart=chk00002 ${_smx_ri_opt} > nostep.log 2>&1"
          "grep -q 'structure example: finished at t = 0.5 after 0 steps of this run' nostep.log"
          "${_smx_ri_run} inputs_structure_example max_step=2 ${_smx_ri_opt} ${_smx_ri_two} erf.box1.in_box_hi_indices=31 31 31 structure.example.level=1 > two.log 2>&1"
          "grep -q '${_smx_ri_init} 1 steps with 0.125 s, the run stops at t = 1000000000 s or after level-0 step 2, fully compressible: yes' two.log"
          "grep -q 'structure example: finished at t = 0.5 after 4 steps of this run' two.log"
          "${_smx_ri_run} inputs_structure_example_dates max_step=-1 ${_smx_ri_opt} > dates.log 2>&1"
          "grep -q '${_smx_ri_init} 0 steps with 0.25 s, the run stops at t = 1 s and no step limit, fully compressible: yes' dates.log"
          "grep -q 'structure example: finished at t = 1 after 4 steps of this run' dates.log"
          "${_smx_ri_run} inputs_structure_example max_step=2 ${_smx_ri_opt} erf.compressibility_type=Anelastic > anelastic.log 2>&1"
          "grep -q '${_smx_ri_init} 0 steps with 0.25 s, the run stops at t = 1000000000 s or after level-0 step 2, fully compressible: no' anelastic.log"
          "${_smx_ri_run} inputs_structure_example max_step=2 ${_smx_ri_opt} ${_smx_ri_two} erf.box1.in_box_hi_indices=31 31 3 structure.example.level=0 erf.compressibility_type=Anelastic FullyCompressible > mixed.log 2>&1"
          "grep -q '${_smx_ri_init} 0 steps with 0.25 s, the run stops at t = 1000000000 s or after level-0 step 2, fully compressible: yes' mixed.log"
          "${_smx_ri_run} inputs_structure_example max_step=0 ${_smx_ri_opt} erf.timestepping_type=RK3_NoSubstepping > nosubstep.log 2>&1"
          "grep -q '${_smx_ri_init} 0 steps with 0.25 s, the run stops at t = 1000000000 s or after level-0 step 0, fully compressible: yes' nosubstep.log"
          "${_smx_ri_run} inputs_structure_example_defaults max_step=0 ${_smx_ri_opt} > defaults.log 2>&1"
          "grep -q '${_smx_ri_init} 0 has no fixed step, the run has no stop time or after level-0 step 0, fully compressible: yes' defaults.log"
          "grep -q 'structure example: finished at t = 0 after 0 steps of this run' defaults.log")
      set(_smx_ri_logs one nostep two dates anelastic mixed nosubstep defaults)
      set(_smx_ri_attach "")
      foreach(_log IN LISTS _smx_ri_logs)
        list(APPEND _smx_ri_cmd "test `grep -c 'structure example: finished' ${_log}.log` -eq 1")
        list(APPEND _smx_ri_attach "${_smx_ri_dir}/${_log}.log")
      endforeach()
      list(JOIN _smx_ri_cmd " && " _smx_ri_cmd)
      add_test(NAME Structures_ExampleModel_RunInfo
               COMMAND sh -c "${_smx_ri_cmd}"
               WORKING_DIRECTORY ${_smx_ri_dir})
      set_tests_properties(Structures_ExampleModel_RunInfo PROPERTIES
          LABELS "regression;structures" TIMEOUT 600 PROCESSORS 2
          ATTACHED_FILES_ON_FAIL "${_smx_ri_attach}")
      add_test_abort(Structures_Abort_FinerLevelCovers ${_smx_src} inputs_structure_example
                     "structure model .example. couples to level 0, but level 1 covers part of its support"
                     "${_smx_finer} erf.box1.in_box_lo_indices=8 8 8 erf.box1.in_box_hi_indices=23 23 23")
      # erf-model/ERF#5056: a stretched mesh (node levels at 0, 20, 40.4, 61.2, 82.4, ... 171.7, 195.1, ... m)
      # and a level-1 box aloft, which has no box at the ground. Over coarse cells 4 to 7 in z (82 to 172 m),
      # inside the kernel's reach (50 to 350 m), the run must stop. It must run with the same box beside the
      # reach (the point at x = y = 100 m with a 20 m width, reach 40 to 160 m across; the box over 250 to
      # 400 m), and with a box above the reach (the point at z = 60 m with a 15 m width, reach 15 to 105 m;
      # the box over coarse cells 8 to 11, 172 to 268 m, in the point's own columns).
      set(_smx_aloft "${_smx_finer} erf.grid_stretching_ratio=1.02 erf.initial_dz=20.0")
      add_test_abort(Structures_Abort_FinerLevelAloft ${_smx_src} inputs_structure_example
                     "structure model .example. couples to level 0, but level 1 covers part of its support"
                     "${_smx_aloft} erf.box1.in_box_lo_indices=8 8 8 erf.box1.in_box_hi_indices=23 23 15")
      set(_smx_al_names Structures_ExampleModel_FinerLevelAloftBeside Structures_ExampleModel_FinerLevelAloftAbove)
      set(_smx_al_args_0 "structure.example.position=100 100 200 structure.example.epsilon=20 erf.box1.in_box_lo_indices=20 20 8 erf.box1.in_box_hi_indices=31 31 15")
      set(_smx_al_args_1 "structure.example.position=200 200 60 structure.example.epsilon=15 erf.box1.in_box_lo_indices=8 8 16 erf.box1.in_box_hi_indices=23 23 23")
      foreach(_smx_al RANGE 0 1)
        list(GET _smx_al_names ${_smx_al} _smx_al_name)
        set(_smx_al_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_smx_al_name})
        file(MAKE_DIRECTORY ${_smx_al_dir})
        file(COPY ${_smx_src}/inputs_structure_example DESTINATION ${_smx_al_dir})
        add_test(NAME ${_smx_al_name}
                 COMMAND sh -c "${_smx_mpi} ${_smx_exe} inputs_structure_example max_step=2 erf.plot_int_1=-1 erf.check_int=-1 amrex.call_addr2line=0 ${_smx_aloft} ${_smx_al_args_${_smx_al}} > run.log 2>&1 && grep -q 'structure example: t = 0.5 ' run.log"
                 WORKING_DIRECTORY ${_smx_al_dir})
        set_tests_properties(${_smx_al_name} PROPERTIES
            LABELS "regression;structures" TIMEOUT 600 PROCESSORS 2
            ATTACHED_FILES_ON_FAIL "${_smx_al_dir}/run.log")
      endforeach()
      # The model on level 1 (a box over 100 to 300 m in x and y around the point, the kernel's reach
      # 150 to 250 m, at all heights), so level 0 steps with the model's source restricted onto it
      # (ERF::make_structure_coarse_sources). With erf.v = 1 ERF prints the force of the restricted source
      # and of the model's source, which must agree to 1e-12 and equal the model's 50 N along x (check_coarse_force.awk,
      # which also catches a Jacobian missing on both levels alike). The checkpoint holds
      # the model's level-1 source (chk/StructureCoarseSource), so a restart from step 8 on 3 ranks instead
      # of 2 must reproduce the final plotfile: without it level 0 would step 9 without the force, and the
      # velocities differ by 1e-4 or more. On a uniform mesh at zero tolerance, and over a ridge
      # (the restriction with the mesh Jacobian; without it the force differs by about 1e-3) to 1e-12
      # relative: on a fitted mesh the example model's restart differs by round-off (1e-16) also with one
      # level and before this check existed. A second restart regrids level 1 into 4^3-cell boxes before
      # the model's first step (erf.regrid_int = 1, amr.max_grid_size = 4): the same region, chunked
      # differently, so the checkpointed source must be kept (to 1e-12; dropping it misses by 7e-4).
      # On Apple clang (arm64) the terrain restart on 3 ranks differs by up to 2.7e-11 relative (erf-model/ERF#5630).
      #
      # Structures_ExampleModel_CoarseSourceRestartHeat and ...HeatTerrain (double precision only) run the
      # same cases with the model also heating the air (structure.example.heat = 1e6 kg K/s of rho theta,
      # theta in the plotfiles). They check the heat's restriction (check_coarse_heat.awk: the integral on
      # level 0 equals the model's, and on the uniform mesh equals 1e6) and its checkpoint
      # (chk/StructureCoarseSource/cells). On the uniform mesh a restart from that checkpoint with the heat
      # file removed must run, say that it has no heat, and differ at step 9 from the restart with it (by
      # 0.11 relative in the level-0 velocity), so the coarser level does step with the restricted heat.
      set(_smx_cr_names Structures_ExampleModel_CoarseSourceRestart Structures_ExampleModel_CoarseSourceRestartTerrain)
      set(_smx_cr_terrain "erf.terrain_type=StaticFittedMesh prob.custom_terrain_type=ScharMountain prob.a=80.0 prob.hm=60.0 prob.lambda=1.0e9 erf.grid_stretching_ratio=1.08 erf.initial_dz=12.0")
      set(_smx_cr_args_0 "")
      set(_smx_cr_args_1 "${_smx_cr_terrain}")
      # In single precision the restart on 3 ranks differs from the straight run by round-off of
      # up to 6e-7 relative, and the two forces by 8e-8: these checks then use 1e-5, still a factor
      # of 10 below the 1e-4 to 1e-3 that a dropped source or a missing Jacobian gives.
      if(ERF_PRECISION STREQUAL "SINGLE")
        set(_smx_cr_tol "1e-5")
        set(_smx_cr_rtol_0 "1e-5")
      else()
        set(_smx_cr_tol "1e-12")
        set(_smx_cr_rtol_0 "0")
      endif()
      set(_smx_cr_rtol_1 "${_smx_cr_tol}")
      set(_smx_cr_rtol4_0 "${_smx_cr_tol}")
      set(_smx_cr_rtol4_1 "${_smx_cr_tol}")
      set(_smx_cr_last 1)
      # The heat tests. 1e6 kg K/s of rho theta in the kernel around the point, without gravity,
      # expands the air there strongly over the 4 s. The kernel's normalization is summed over the
      # ranks (Source/MovingBodies/Core/ERF_ActuatorSpreading.cpp) in an order that depends on the
      # boxes, so a restart on 3 ranks instead of 2, or regridded into other boxes, starts from source
      # values that differ by about 1e-16. Without the heat that stays 1e-16 in the velocities on the
      # uniform mesh; with it the pressure perturbation, a difference of two nearly equal numbers,
      # magnifies it to 1.2e-12 relative (terrain, 3 ranks) and 1.5e-12 (uniform, regridded), so those
      # comparisons use 1e-10; the uniform restart on the same grids stays bitwise and keeps 0. A
      # restart without the checkpointed heat misses by 3e-2 or more. In single precision the
      # magnified round-off would reach 1e-3, so these tests run in double precision only.
      if(NOT ERF_PRECISION STREQUAL "SINGLE")
        list(APPEND _smx_cr_names Structures_ExampleModel_CoarseSourceRestartHeat Structures_ExampleModel_CoarseSourceRestartHeatTerrain)
        set(_smx_cr_heat_opt "structure.example.heat=1.0e6 erf.plot_vars_1=density theta x_velocity y_velocity z_velocity structure_example_fx structure_example_fy structure_example_fz")
        set(_smx_cr_args_2 "${_smx_cr_heat_opt}")
        set(_smx_cr_args_3 "${_smx_cr_heat_opt} ${_smx_cr_terrain}")
        set(_smx_cr_rtol_2 "0")
        set(_smx_cr_rtol_3 "1e-10")
        set(_smx_cr_rtol4_2 "1e-10")
        set(_smx_cr_rtol4_3 "1e-10")
        # On the uniform mesh the heat on level 1 must also be the model's 1e6
        set(_smx_cr_heat_2 "-v heat=1.0e6")
        set(_smx_cr_heat_3 "")
        set(_smx_cr_last 3)
      endif()
      set(_smx_cr_common "amr.max_level=1 structure.example.level=1 structure.example.epsilon=12.5 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo_indices=8 8 0 erf.box1.in_box_hi_indices=23 23 31 erf.v=1 amrex.call_addr2line=0")
      set(_smx_mpi3 "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 3 ${MPIEXEC_PREFLAGS}")
      foreach(_smx_cr RANGE 0 ${_smx_cr_last})
        list(GET _smx_cr_names ${_smx_cr} _smx_cr_name)
        set(_smx_cr_args "${_smx_cr_args_${_smx_cr}}")
        # The heat's checks (heat tests only): the integrals on the two levels, the heat in the
        # checkpoint, and (uniform mesh) the restart from a checkpoint without it
        set(_smx_cr_hchk_straight "")
        set(_smx_cr_hchk_restart "")
        set(_smx_cr_hchk_restart4 "")
        set(_smx_cr_hchk_file "")
        set(_smx_cr_noheat "")
        if(_smx_cr GREATER 1)
          set(_smx_cr_hchk " && awk -v tol=${_smx_cr_tol} ${_smx_cr_heat_${_smx_cr}} -f ${_smx_src_abs}/check_coarse_heat.awk")
          set(_smx_cr_hchk_straight "${_smx_cr_hchk} straight.log")
          set(_smx_cr_hchk_restart "${_smx_cr_hchk} restart.log")
          set(_smx_cr_hchk_restart4 "${_smx_cr_hchk} restart4.log")
          set(_smx_cr_hchk_file " && test -f chk00008/StructureCoarseSource/cells_H")
          if(_smx_cr EQUAL 2)
            set(_smx_cr_noheat " && cp -R chk00008 chk_noheat && rm chk_noheat/StructureCoarseSource/cells_* && mkdir rstn rst9 && cd rstn && ${_smx_mpi} ${_smx_exe} ../inputs_structure_example ${_smx_cr_common} ${_smx_cr_args} erf.restart=../chk_noheat max_step=9 erf.check_int=-1 erf.plot_int_1=9 > ../noheat.log 2>&1 && cd ../rst9 && ${_smx_mpi} ${_smx_exe} ../inputs_structure_example ${_smx_cr_common} ${_smx_cr_args} erf.restart=../chk00008 max_step=9 erf.check_int=-1 erf.plot_int_1=9 > ../rst9.log 2>&1 && cd .. && grep -q 'StructureCoarseSource holds no heat source; the coarser levels take their steps until the model.s first step without it' noheat.log && test -f rstn/plt00009/Header && test -f rst9/plt00009/Header && ! ${FCOMPARE_EXE} --abs_tol 0 --rel_tol 1e-10 rst9/plt00009 rstn/plt00009 > heat_matters.txt 2>&1")
          endif()
        endif()
        set(_smx_cr_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_smx_cr_name})
        file(MAKE_DIRECTORY ${_smx_cr_dir})
        file(COPY ${_smx_src}/inputs_structure_example DESTINATION ${_smx_cr_dir})
        add_test(NAME ${_smx_cr_name}
                 COMMAND sh -c "rm -rf plt0* chk0* chk_noheat rst rst4 rstn rst9 && ${_smx_mpi} ${_smx_exe} inputs_structure_example ${_smx_cr_common} ${_smx_cr_args} > straight.log 2>&1 && awk -v tol=${_smx_cr_tol} -v force=\"50 0 0\" -f ${_smx_src_abs}/check_coarse_force.awk straight.log${_smx_cr_hchk_straight} && grep -q '^1$' chk00008/StructureCoarseSource/Level${_smx_cr_hchk_file} && mkdir rst && cd rst && ${_smx_mpi3} ${_smx_exe} ../inputs_structure_example ${_smx_cr_common} ${_smx_cr_args} erf.restart=../chk00008 erf.check_int=-1 > ../restart.log 2>&1 && cd .. && awk -v tol=${_smx_cr_tol} -v force=\"50 0 0\" -f ${_smx_src_abs}/check_coarse_force.awk restart.log${_smx_cr_hchk_restart} && ${FCOMPARE_EXE} --abs_tol 0 --rel_tol ${_smx_cr_rtol_${_smx_cr}} plt00016 rst/plt00016 && mkdir rst4 && cd rst4 && ${_smx_mpi3} ${_smx_exe} ../inputs_structure_example ${_smx_cr_common} ${_smx_cr_args} erf.restart=../chk00008 erf.check_int=-1 erf.regrid_int=1 amr.max_grid_size=4 > ../restart4.log 2>&1 && cd .. && awk -v tol=${_smx_cr_tol} -v force=\"50 0 0\" -f ${_smx_src_abs}/check_coarse_force.awk restart4.log${_smx_cr_hchk_restart4} && ${FCOMPARE_EXE} --allow_diff_grids --abs_tol 0 --rel_tol ${_smx_cr_rtol4_${_smx_cr}} plt00016 rst4/plt00016${_smx_cr_noheat}"
                 WORKING_DIRECTORY ${_smx_cr_dir})
        set_tests_properties(${_smx_cr_name} PROPERTIES
            LABELS "regression;structures" TIMEOUT 600 PROCESSORS 3
            ATTACHED_FILES_ON_FAIL "${_smx_cr_dir}/straight.log;${_smx_cr_dir}/restart.log;${_smx_cr_dir}/restart4.log;${_smx_cr_dir}/noheat.log;${_smx_cr_dir}/heat_matters.txt")
      endforeach()
      # has_heat_sources() must agree on every rank and never change (it decides collective calls)
      # On two ranks (add_test_abort runs on one, where ranks cannot disagree)
      set(_smx_hr_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Structures_Abort_HeatDiffersByRank)
      file(MAKE_DIRECTORY ${_smx_hr_dir})
      file(COPY ${_smx_src}/inputs_structure_example DESTINATION ${_smx_hr_dir})
      add_test(NAME Structures_Abort_HeatDiffersByRank
               COMMAND sh -c "${_smx_mpi} ${_smx_exe} inputs_structure_example max_step=1 erf.plot_int_1=-1 erf.check_int=-1 amrex.call_addr2line=0 structure.example.heat=1.0e6 structure.example.test_heat=rank0 2>&1 | tee abort.log"
               WORKING_DIRECTORY ${_smx_hr_dir})
      set_tests_properties(Structures_Abort_HeatDiffersByRank PROPERTIES
          LABELS "regression;structures" TIMEOUT 600 PROCESSORS 2
          PASS_REGULAR_EXPRESSION "structure model .example.: has_heat_sources.. differs between ranks"
          ATTACHED_FILES_ON_FAIL "${_smx_hr_dir}/abort.log")
      add_test_abort(Structures_Abort_HeatChanges ${_smx_src} inputs_structure_example
                     "structure model .example.: has_heat_sources.. changed during the run"
                     "structure.example.heat=1.0e6 structure.example.test_heat=changes")
      add_test_abort(Structures_Abort_ExampleTestHeat ${_smx_src} inputs_structure_example
                     "structure.example.test_heat must be none, rank0 or changes, got wrong"
                     "structure.example.test_heat=wrong")
      add_test_abort(Structures_Abort_UnknownModel ${_smx_src} inputs_structure_example
                     "erf.structures.model = .no_such_model. is not one of the structure models compiled in .*\"example\""
                     "erf.structures.model=no_such_model")
      # A support box with a NaN, or with its low end above its high end, stops the run with the model's name
      # (structure.example.test_support makes the example return one). The check runs with a finer level.
      add_test_abort(Structures_Abort_SupportNaN ${_smx_src} inputs_structure_example
                     "structure model .example.: support.. returned a box with a NaN or with its low end above its high end .direction 1: "
                     "${_smx_finer} erf.box1.in_box_lo_indices=0 0 0 erf.box1.in_box_hi_indices=31 31 3 structure.example.test_support=nan")
      add_test_abort(Structures_Abort_SupportInverted ${_smx_src} inputs_structure_example
                     "structure model .example.: support.. returned a box with a NaN or with its low end above its high end .direction 0: "
                     "${_smx_finer} erf.box1.in_box_lo_indices=0 0 0 erf.box1.in_box_hi_indices=31 31 3 structure.example.test_support=inverted")
      add_test_abort(Structures_Abort_ExampleTestSupport ${_smx_src} inputs_structure_example
                     "structure.example.test_support must be reach, nan or inverted, got box"
                     "structure.example.test_support=box")
      add_test_abort(Structures_Abort_ExampleLevel ${_smx_src} inputs_structure_example
                     "structure.example.level must be -1 .the finest level. or 0 to amr.max_level = 0, got 1"
                     "structure.example.level=1")
    elseif(NOT ERF_STRUCTURE_MODEL_DIRS)
      add_test_abort(Structures_Abort_NoModelBuiltIn ${_smx_src} inputs_structure_example
                     "erf.structures.model = .example. is not one of the structure models compiled in .none"
                     "")
    endif()
  else()
    add_test_abort(Structures_Abort_NoCoupling ${_smx_src} inputs_structure_example
                   "erf.structures.model needs ERF built with the structure coupling"
                   "")
  endif()
endif()

#=============================================================================
# The terrain Poisson operator at Neumann faces (#4272)
#
# FFT-preconditioned GMRES solves the anelastic projection on a terrain-fitted mesh with
# ERF's own operator.  At a coarse/fine face of a refined level, and at a wall or inflow
# face of the domain, it used to mirror the solution into the ghost cell only, which leaves
# the terrain cross term in the flux through the face: on sloping terrain the problem had
# no solution and the refined level never converged.  The operator now sets the whole flux
# there to zero.  Tests/test_files/TerrainPoisson_Hill is a 100 m hill whose refined patch has
# all four coarse/fine faces on its flanks; check_terrain_poisson_divergence.py reads the
# divergence ERF prints after every solve (erf.mg_v = 1).  Measured on 2 ranks over 6 steps:
# level 1 leaves at most 9.5e-10 above the mean subtracted from the singular problem, where
# the earlier operator (development at 905623352) left up to 1.6e-2 (all 25 solves fail).  The same deck boxed in by
# slip walls on one level (the hill's slopes reach the walls): 1.7e-9 against 7.6e-4 (6 of
# 13 solves failed).  The general-terrain projection needs the FFT build.
#=============================================================================
function(add_test_terrain_poisson_divergence TEST_NAME TEST_FILES_DIR LEVEL)
    set(oneValueArgs "COMMON_OPTIONS" "MAX_RATIO" "MAX_MEAN")
    cmake_parse_arguments(ADD_TEST_TPD "" "${oneValueArgs}" "" ${ARGN})
    if(ADD_TEST_TPD_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "add_test_terrain_poisson_divergence(${TEST_NAME}): unknown arguments "
                            "'${ADD_TEST_TPD_UNPARSED_ARGUMENTS}'")
    endif()
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_terrain_poisson_divergence.py"
        "-DLEVEL=${LEVEL}"
        "-DMAX_RATIO=${ADD_TEST_TPD_MAX_RATIO}"
        "-DMAX_MEAN=${ADD_TEST_TPD_MAX_MEAN}"
        "-DCOMMON_OPTIONS=${ADD_TEST_TPD_COMMON_OPTIONS}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTerrainPoissonDivergence.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 1200
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/run/simulation.log")
endfunction(add_test_terrain_poisson_divergence)

if(ERF_ENABLE_MPI AND NOT WIN32)
  # The hill on one level, boxed in by slip walls where its slopes reach them
  set(_tp_walls "amr.max_level=0 geometry.is_periodic=0 0 0 xlo.type=SlipWall xhi.type=SlipWall ylo.type=SlipWall yhi.type=SlipWall geometry.prob_lo=-640 -640 0 geometry.prob_hi=640 640 640 amr.n_cell=16 16 16")
  # A refined level that stops inside the domain in z (k 4-11 of 16), one-way coupled, and the
  # largest net inflow its solves may leave (with the coarse Omega on its top and bottom)
  set(_tp_partial "erf.box1.in_box_lo_indices_crse=8 12 4 erf.box1.in_box_hi_indices_crse=19 23 11 erf.coupling_type=OneWay")
  set(_tp_partial_mean "1.0e-7")
  set(_tp_partial_4lev "amr.max_level=3 amr.ref_ratio_vect=2 2 1 2 2 1 2 2 1 erf.refinement_indicators=box1 box2 box3 erf.box1.in_box_lo_indices_crse=8 12 4 erf.box1.in_box_hi_indices_crse=19 23 11 erf.box2.max_level=2 erf.box2.in_box_lo_indices_crse=20 28 5 erf.box2.in_box_hi_indices_crse=35 43 10 erf.box3.max_level=3 erf.box3.in_box_lo_indices_crse=48 64 6 erf.box3.in_box_hi_indices_crse=63 79 9 erf.coupling_type=OneWay")
  # Two separate refined patches on the hill's flanks (two regions on level 1)
  set(_tp_two_patches "amr.grid_eff=0.99 erf.refinement_indicators=box1 box2 erf.box1.in_box_lo_indices_crse=4 8 0 erf.box1.in_box_hi_indices_crse=11 15 15 erf.box2.max_level=1 erf.box2.in_box_lo_indices_crse=20 16 0 erf.box2.in_box_hi_indices_crse=27 23 15")
  if(ERF_TEST_PYTHON)
    # The checker's own verdicts on made-up logs (no ERF run)
    add_test(NAME TerrainPoisson_DivergenceChecker_SelfTest COMMAND ${CMAKE_COMMAND}
        "-DPYTHON_EXE=${ERF_TEST_PYTHON}"
        "-DCHECKER=${CMAKE_CURRENT_SOURCE_DIR}/check_terrain_poisson_divergence.py"
        "-DWORKING_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_DivergenceChecker_SelfTest"
        -P ${PROJECT_SOURCE_DIR}/Tests/CheckTerrainPoissonDivergenceSelfTest.cmake)
    set_tests_properties(TerrainPoisson_DivergenceChecker_SelfTest
        PROPERTIES
        TIMEOUT 60
        PROCESSORS 1
        LABELS "unit")
  endif()
  if(ERF_ENABLE_FFT AND ERF_TEST_PYTHON)
    # FFT projection of an anelastic warm bubble under an Outflow top (FFTProjection_Bubble)
    set(_fft_stretch "erf.initial_dz=4.0 erf.grid_stretching_ratio=1.15 geometry.prob_hi=320.0 320.0 116.00666947929889")
    set(_fft_one_end "amr.max_level=1 erf.refinement_indicators=box1 erf.box1.in_box_lo=0.0 80.0 0.0 erf.box1.in_box_hi=120.0 240.0 116.0")
    # #5185: on a stretched mesh the top-face flux read stretched_dz one past its end and left
    # 2.7e-5 of the 4.3e-5 divergence before the solve in the top layer; now 7e-20
    add_test_terrain_poisson_divergence(FFTProjection_StretchedOutflowTop FFTProjection_Bubble 0
        COMMON_OPTIONS "${_fft_stretch}")
    # #5186: a refined box that reaches only x = 0 of the periodic x direction got a mixed
    # (periodic, even) pair, which AMReX's FFT solvers stop on; now both faces are Neumann.
    # Constant dz (FFT::Poisson) and stretched dz (FFT::PoissonHybrid)
    add_test_terrain_poisson_divergence(FFTProjection_OneEndedPeriodic FFTProjection_Bubble "0 1"
        COMMON_OPTIONS "${_fft_one_end}")
    add_test_terrain_poisson_divergence(FFTProjection_OneEndedPeriodic_Stretched FFTProjection_Bubble "0 1"
        COMMON_OPTIONS "${_fft_stretch} ${_fft_one_end}")
    # A refined region that reaches a lateral Outflow face (and not the top) has a Dirichlet
    # face, so its problem is not singular.  project_momenta took only the top into account on
    # a refined level and subtracted the mean of the divergence (up to 3.9e-14 here), which the
    # solve then left behind; now no mean is subtracted.  Level 0 starts from too little
    # divergence (2e-11) for the check, so only level 1 is checked.
    add_test_terrain_poisson_divergence(FFTProjection_RefinedLateralOutflow FFTProjection_Bubble 1
        COMMON_OPTIONS "${_fft_one_end} zhi.type=SlipWall geometry.is_periodic=0 1 0 xlo.type=Outflow xhi.type=SlipWall prob.bubble_x_c=60.0"
        MAX_MEAN 0)
    # Two levels: the refined level converges
    add_test_terrain_poisson_divergence(TerrainPoisson_TwoLevelHill TerrainPoisson_Hill 1)
    # One level in a box of slip walls on the hill's slopes: the wall part of the fix
    add_test_terrain_poisson_divergence(TerrainPoisson_SlopingWalls TerrainPoisson_Hill 0
        COMMON_OPTIONS "${_tp_walls}")
    # Two separate refined patches on the hill's flanks, so level 1 has two regions.  The
    # projection walked the level's boxes while reading the region's map-factor and area
    # arrays (numbered over the region's boxes only), and development stopped here with a
    # segmentation fault; the loops now use the region's own arrays
    add_test_terrain_poisson_divergence(TerrainPoisson_TwoPatches TerrainPoisson_Hill 1
        COMMON_OPTIONS "${_tp_two_patches}")
    # A refined level over the hill that stops inside the domain in z (k 4-11 of 16, 25-75 %),
    # one-way coupled.  Development stopped it at start-up: gmres_fft got the whole column's dz
    # (AMReX FFT assert), and the momenta just below and above the level were never filled, so
    # the slope turned unset memory into a divergence of 1e147.  The flux through the level's
    # top and bottom now comes from the coarse Omega, so the mean the solve subtracts (the net
    # inflow) stays at 7e-9; with the coarse (rho w) on those faces instead it was 2.8e-6 (limit 1e-7).
    add_test_terrain_poisson_divergence(TerrainPoisson_PartialDepth TerrainPoisson_Hill 1
        COMMON_OPTIONS "${_tp_partial}" MAX_MEAN "${_tp_partial_mean}")
    # Four levels, each nested in the one below and each stopping inside the domain in z
    # (k 4-11, 5-10 and 6-9 of 16; ratio 2 2 1), so every refined level has coarse/fine faces
    # at its top and bottom and takes its flux there from the level below.  Every level's
    # solves are checked.
    add_test_terrain_poisson_divergence(TerrainPoisson_PartialDepth_FourLevels TerrainPoisson_Hill "1 2 3"
        COMMON_OPTIONS "${_tp_partial_4lev}" MAX_MEAN "${_tp_partial_mean}")
    # Map factors other than one (erf.test_mapfactor: 0.5 and 0.25): the projection adds the
    # map-factor scaled fluxes, which change the divergence by m_x m_y times A phi, so the
    # equation solved is A phi = rhs / (m_x m_y).  Without that division every solve left
    # 1 - m_x m_y = 75 % of the divergence (1.17e-2 of 1.56e-2 on level 0)
    add_test_terrain_poisson_divergence(TerrainPoisson_MapFactors TerrainPoisson_Hill 1
        COMMON_OPTIONS "erf.test_mapfactor=true erf.timestepping_type=RK2")
    add_test_terrain_poisson_divergence(TerrainPoisson_MapFactors_Walls TerrainPoisson_Hill 0
        COMMON_OPTIONS "${_tp_walls} erf.test_mapfactor=true erf.timestepping_type=RK2")
    # The answer on two levels must not depend on the decomposition (one box on one rank
    # against level-1 boxes split in x and y on NP ranks; they agree to 1e-14) or on a
    # restart, which re-makes the solve from the checkpoint
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_Hill_BoxParity/input_sounding")
    add_test_box_parity(TerrainPoisson_Hill_BoxParity TerrainPoisson_Hill "plt00006"
        COMMON_OPTIONS "${_tph_snd}"
        REFERENCE_OPTIONS "amr.max_grid_size=1024"
        SPLIT_OPTIONS "amr.max_grid_size_x=12 amr.max_grid_size_y=8"
        FCOMPARE_RTOL "1.0e-9")
    # The same for a level that stops inside the domain in z: its top and bottom faces are
    # set from the coarse Omega in the fills, which must reach the ghost copies of those faces
    # in the neighboring boxes too, or the answer depends on how the level is cut
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_PartialDepth_BoxParity/input_sounding")
    add_test_box_parity(TerrainPoisson_PartialDepth_BoxParity TerrainPoisson_Hill "plt00006"
        COMMON_OPTIONS "${_tph_snd} ${_tp_partial}"
        REFERENCE_OPTIONS "amr.max_grid_size=1024"
        SPLIT_OPTIONS "amr.max_grid_size_x=12 amr.max_grid_size_y=8"
        FCOMPARE_RTOL "1.0e-9")
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_Hill_Restart/input_sounding")
    add_test_restart_parity(TerrainPoisson_Hill_Restart TerrainPoisson_Hill 3 6
        COMMON_OPTIONS "${_tph_snd}"
        FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
  endif()
  # amrex::MLTerrainPoisson (erf.terrain_poisson_solver = mlmg, gmres_mlmg) needs no FFT, so
  # these run in every MPI build.  Measured on 2 ranks: level 1 of the hill leaves at most
  # 1.1e-8 (mlmg) and 1.1e-9 (gmres_mlmg) above the subtracted mean, the walls 1.0e-8 and
  # 9.6e-10 at the default tolerance (1e-8), 1.8x and 20x below the checker's limit (2e-8).
  # They run at 1e-10 so that the margin does not depend on the compiler or the rank layout:
  # then at most 1.2e-11 is left (2 ranks, all six tests), over 1000x below the limit.
  set(_tp_mg_tol "erf.poisson_reltol=1e-10 erf.poisson_abstol=1e-12")
  if(ERF_TEST_PYTHON)
    foreach(_tp_solver mlmg gmres_mlmg)
      add_test_terrain_poisson_divergence(TerrainPoisson_TwoLevelHill_${_tp_solver} TerrainPoisson_Hill 1
          COMMON_OPTIONS "${_tp_mg_tol} erf.terrain_poisson_solver=${_tp_solver}")
      add_test_terrain_poisson_divergence(TerrainPoisson_PartialDepth_${_tp_solver} TerrainPoisson_Hill 1
          COMMON_OPTIONS "${_tp_partial} ${_tp_mg_tol} erf.terrain_poisson_solver=${_tp_solver}"
          MAX_MEAN "${_tp_partial_mean}")
      add_test_terrain_poisson_divergence(TerrainPoisson_SlopingWalls_${_tp_solver} TerrainPoisson_Hill 0
          COMMON_OPTIONS "${_tp_walls} ${_tp_mg_tol} erf.terrain_poisson_solver=${_tp_solver}")
    endforeach()
  endif()
  # The multigrid's smoother and bottom solver see the boxes, so two layouts converge to
  # answers that differ at the solver tolerance (1e-7 relative at the default 1e-8, 1e-12 at
  # 1e-11).  At the tighter tolerance a defect at a box boundary would stand out.
  set(_tp_tight "erf.poisson_reltol=1e-11 erf.poisson_abstol=1e-14")
  set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_Hill_BoxParity_MLMG/input_sounding")
  add_test_box_parity(TerrainPoisson_Hill_BoxParity_MLMG TerrainPoisson_Hill "plt00006"
      COMMON_OPTIONS "${_tph_snd} ${_tp_tight} erf.terrain_poisson_solver=mlmg"
      REFERENCE_OPTIONS "amr.max_grid_size=1024"
      SPLIT_OPTIONS "amr.max_grid_size_x=12 amr.max_grid_size_y=8"
      FCOMPARE_RTOL "1.0e-9")
  set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_Hill_Restart_MLMG/input_sounding")
  add_test_restart_parity(TerrainPoisson_Hill_Restart_MLMG TerrainPoisson_Hill 3 6
      COMMON_OPTIONS "${_tph_snd} erf.terrain_poisson_solver=mlmg"
      FCOMPARE_RTOL "0.0" FCOMPARE_ATOL "0.0")
  if(ERF_ENABLE_FFT)
    # The solvers solve the same equations: FFT-GMRES with the zero-flux operator (one box,
    # one rank) against MLMG (split boxes, NP ranks), both at the tight tolerance.  Measured:
    # u, v, w agree to 3e-12 relative on two levels and 1.7e-10 within the walls; the
    # FFT-GMRES operator before erf-model/ERF#4279 differed from MLMG by 5e-3.
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_Hill_SolverAgreement/input_sounding")
    add_test_box_parity(TerrainPoisson_Hill_SolverAgreement TerrainPoisson_Hill "plt00006"
        COMMON_OPTIONS "${_tph_snd} ${_tp_tight}"
        REFERENCE_OPTIONS "amr.max_grid_size=1024 erf.terrain_poisson_solver=gmres_fft"
        SPLIT_OPTIONS "amr.max_grid_size_x=12 amr.max_grid_size_y=8 erf.terrain_poisson_solver=mlmg"
        FCOMPARE_RTOL "1.0e-8")
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_SlopingWalls_SolverAgreement/input_sounding")
    add_test_box_parity(TerrainPoisson_SlopingWalls_SolverAgreement TerrainPoisson_Hill "plt00006"
        COMMON_OPTIONS "${_tph_snd} ${_tp_tight} ${_tp_walls}"
        REFERENCE_OPTIONS "erf.terrain_poisson_solver=gmres_fft"
        SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 erf.terrain_poisson_solver=mlmg"
        FCOMPARE_RTOL "1.0e-8")
    # The walled hill with an Outflow face at x-hi, where the solvers have a Dirichlet face
    # (a non-singular problem): FFT-GMRES on one box against MLMG on split boxes
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_OutflowFace_SolverAgreement/input_sounding")
    add_test_box_parity(TerrainPoisson_OutflowFace_SolverAgreement TerrainPoisson_Hill "plt00006"
        COMMON_OPTIONS "${_tph_snd} ${_tp_tight} ${_tp_walls} xhi.type=Outflow"
        REFERENCE_OPTIONS "erf.terrain_poisson_solver=gmres_fft"
        SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 erf.terrain_poisson_solver=mlmg"
        FCOMPARE_RTOL "1.0e-8")
    # erf-model/ERF#5522: a mesh stretched in z (first layer 20 m, each layer 1.1 times the one
    # below).  The two operators must take the slope term at the bottom and at the top of a
    # region with the same spacing, the distance between the centers of the two cells inside.
    # A refined level that stops inside the domain in z (k 4-11 of 16) has both faces on
    # sloping coordinate surfaces: before, ERF took the spacing at its bottom from the node
    # below and AMReX from the first cell, and FFT-GMRES and MLMG differed by 8.5e-4 on level
    # 1 (measured on development); now they agree to 5e-12.  The walled hill on the same
    # mesh covers the ground and the z-face fluxes next to the walls.  It is a consistency
    # check: the two operators agreed there on development too (3.9e-11), and it fails
    # (as SlopingWalls does) when only one of them drops the wall face from the z-face flux.
    set(_tp_stretch "erf.initial_dz=20.0 erf.grid_stretching_ratio=1.1")
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_PartialDepthStretched_SolverAgreement/input_sounding")
    add_test_box_parity(TerrainPoisson_PartialDepthStretched_SolverAgreement TerrainPoisson_Hill "plt00006"
        COMMON_OPTIONS "${_tph_snd} ${_tp_tight} ${_tp_partial} ${_tp_stretch} geometry.prob_hi=1280 1280 718.9945972714437"
        REFERENCE_OPTIONS "amr.max_grid_size=1024 erf.terrain_poisson_solver=gmres_fft"
        SPLIT_OPTIONS "amr.max_grid_size_x=12 amr.max_grid_size_y=8 erf.terrain_poisson_solver=mlmg"
        FCOMPARE_RTOL "1.0e-8")
    set(_tp_walls_stretch "amr.max_level=0 geometry.is_periodic=0 0 0 xlo.type=SlipWall xhi.type=SlipWall ylo.type=SlipWall yhi.type=SlipWall geometry.prob_lo=-640 -640 0 geometry.prob_hi=640 640 718.9945972714437 amr.n_cell=16 16 16")
    set(_tph_snd "erf.input_sounding_file=${CMAKE_CURRENT_BINARY_DIR}/test_files/TerrainPoisson_StretchedWalls_SolverAgreement/input_sounding")
    add_test_box_parity(TerrainPoisson_StretchedWalls_SolverAgreement TerrainPoisson_Hill "plt00006"
        COMMON_OPTIONS "${_tph_snd} ${_tp_tight} ${_tp_walls_stretch} ${_tp_stretch}"
        REFERENCE_OPTIONS "erf.terrain_poisson_solver=gmres_fft"
        SPLIT_OPTIONS "amr.max_grid_size_x=8 amr.max_grid_size_y=8 erf.terrain_poisson_solver=mlmg"
        FCOMPARE_RTOL "1.0e-8")
  endif()
  # Two separate refined patches (two regions on level 1) with MLMG
  if(ERF_TEST_PYTHON)
    add_test_terrain_poisson_divergence(TerrainPoisson_TwoPatches_mlmg TerrainPoisson_Hill 1
        COMMON_OPTIONS "${_tp_two_patches} ${_tp_mg_tol} erf.terrain_poisson_solver=mlmg")
    # Map factors other than one (erf.test_mapfactor) with MLMG: in every MPI build, so the
    # map-factor scaling of the projection runs in CI
    add_test_terrain_poisson_divergence(TerrainPoisson_MapFactors_mlmg TerrainPoisson_Hill 1
        COMMON_OPTIONS "erf.test_mapfactor=true ${_tp_mg_tol} erf.terrain_poisson_solver=mlmg erf.timestepping_type=RK2")
    # An Outflow face (a Dirichlet face of the solve) on the walled hill: the problem is not
    # singular, and the solve converges as at the walls (at most 5e-9 left at the default
    # tolerance)
    foreach(_tp_solver mlmg gmres_mlmg)
      add_test_terrain_poisson_divergence(TerrainPoisson_OutflowFace_${_tp_solver} TerrainPoisson_Hill 0
          COMMON_OPTIONS "${_tp_walls} xhi.type=Outflow ${_tp_mg_tol} erf.terrain_poisson_solver=${_tp_solver}")
    endforeach()
    # A strip one cell wide in x between a wall and an Outflow face, over terrain that slopes
    # across the cell (sloped_strip_terrain.txt).  The multigrid keeps all three directions
    # here; solving it as two-dimensional, as for a periodic strip, drops the Outflow face's
    # flux and the terrain terms across the cell, and MLMG then does not converge.
    set(_tp_strip "amr.max_level=0 geometry.is_periodic=0 1 0 xlo.type=SlipWall xhi.type=Outflow geometry.prob_lo=-200 -640 0 geometry.prob_hi=-160 640 640 amr.n_cell=1 32 16 erf.terrain_file_name=${CMAKE_CURRENT_SOURCE_DIR}/test_files/TerrainPoisson_Hill/sloped_strip_terrain.txt")
    foreach(_tp_solver mlmg gmres_mlmg)
      add_test_terrain_poisson_divergence(TerrainPoisson_OneCellStrip_${_tp_solver} TerrainPoisson_Hill 0
          COMMON_OPTIONS "${_tp_strip} ${_tp_mg_tol} erf.terrain_poisson_solver=${_tp_solver}")
    endforeach()
    # Two refined patches at the two ends of the periodic x direction that do not face each
    # other across it (y 2-9 and 20-27): each is solved with a Neumann face there, which is
    # right, so the run goes on.  The check used to compare only the x extents and stopped it.
    add_test_terrain_poisson_divergence(TerrainPoisson_PeriodicApart_mlmg TerrainPoisson_Hill 1
        COMMON_OPTIONS "amr.grid_eff=0.99 erf.refinement_indicators=box1 box2 erf.box1.in_box_lo_indices_crse=0 2 0 erf.box1.in_box_hi_indices_crse=7 9 15 erf.box2.max_level=1 erf.box2.in_box_lo_indices_crse=24 20 0 erf.box2.in_box_hi_indices_crse=31 27 15 ${_tp_mg_tol} erf.terrain_poisson_solver=mlmg")
  endif()
  # An unknown solver stops the run at start-up; MLMG on a region that is not a rectangle (an
  # L-shaped refined level of two boxes; amr.grid_eff keeps AMReX from filling the corner)
  # or on a level whose two patches meet across the periodic x boundary stops at its first
  # solve
  set(_tph_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TerrainPoisson_Hill)
  add_test_abort(TerrainPoisson_Abort_UnknownSolver ${_tph_dir} TerrainPoisson_Hill.i
                 "Unknown enum: fft in AMREX_ENUM.TerrainPoissonSolver"
                 "erf.terrain_poisson_solver=fft")
  add_test_abort(TerrainPoisson_Abort_MLMGNotRectangle ${_tph_dir} TerrainPoisson_Hill.i
                 "erf.terrain_poisson_solver = mlmg or gmres_mlmg needs the boxes of each region of a level to make a rectangle"
                 "erf.terrain_poisson_solver=mlmg amr.grid_eff=0.99 erf.refinement_indicators=box1 box2 erf.box2.max_level=1 erf.box2.in_box_lo_indices_crse=8 4 0 erf.box2.in_box_hi_indices_crse=11 11 15")
  add_test_abort(TerrainPoisson_Abort_MLMGAcrossPeriodic ${_tph_dir} TerrainPoisson_Hill.i
                 "meet across the periodic boundary"
                 "erf.terrain_poisson_solver=mlmg amr.grid_eff=0.99 erf.refinement_indicators=box1 box2 erf.box1.in_box_lo_indices_crse=0 12 0 erf.box1.in_box_hi_indices_crse=7 23 15 erf.box2.max_level=1 erf.box2.in_box_lo_indices_crse=24 12 0 erf.box2.in_box_hi_indices_crse=31 23 15")
  # MLMG that cannot reach its tolerance stops with a message naming the inputs to change
  # (double precision only: single precision raises the tolerances to 1e-6, which it reaches)
  if(ERF_PRECISION STREQUAL "DOUBLE")
    add_test_abort(TerrainPoisson_Abort_MLMGNotConverged ${_tph_dir} TerrainPoisson_Hill.i
                   "Loosen erf.poisson_reltol / erf.poisson_abstol"
                   "erf.terrain_poisson_solver=mlmg erf.poisson_reltol=1e-30 erf.poisson_abstol=1e-30")
  endif()
endif()

# Terrain text files (erf.terrain_file_name; Source/Utils/ERF_TerrainFileChecks.H).  The deck
# is an 800 m x 400 m channel over a north-south ridge with inflow at xlo and outflow at xhi;
# make_tables.py writes the tables.  A malformed or mis-ordered file stops the run with the
# problem named; the base reader accepted four of these and stopped on two without naming
# the file or the problem.  A valid file prints where
# its highest point and steepest slopes sit and the order its heights are read in.
if(NOT WIN32)
  set(_tf_dir ${CMAKE_CURRENT_SOURCE_DIR}/test_files/TerrainFileChecks)
  foreach(_tf_case
      "SwappedLists|swapped_lists.txt|the x values 0 .. 400 do not cover the domain 0 .. 800"
      "XNotIncreasing|x_not_increasing.txt|the x values must increase strictly, but x\\[6\\] = 250 follows x\\[5\\] = 300"
      "TooFewValues|too_few_values.txt|the file ends at line 180"
      "ExtraValues|extra_values.txt|text after line 181"
      "TwoPerLine|two_per_line.txt|line 41 has text after the value"
      "ShortOfDomain|short_of_domain.txt|the x values 0 .. 700 do not cover the domain 0 .. 800")
    string(REPLACE "|" ";" _tf_parts "${_tf_case}")
    list(GET _tf_parts 0 _tf_name)
    list(GET _tf_parts 1 _tf_file)
    list(GET _tf_parts 2 _tf_message)
    add_test_abort(TerrainFile_Abort_${_tf_name} ${_tf_dir} TerrainFileChecks.i
                   "${_tf_message}" "erf.terrain_file_name=${_tf_file}")
  endforeach()

  # The ridge in the middle: the summary names the read order and the slope of the ridge,
  # and the gentle terrain next to the inflow and outflow faces gives no warning
  add_test_abort(TerrainFile_Summary ${_tf_dir} TerrainFileChecks.i
                 "y varies fastest, height n is at \\(x\\[n / ny\\], y\\[n % ny\\]\\).*largest \\|dh/dx\\| 0\\.819[0-9]* at \\(325, 0\\), largest \\|dh/dy\\| 0 at"
                 "erf.terrain_file_name=ridge_middle.txt")
  set_tests_properties(TerrainFile_Summary PROPERTIES FAIL_REGULAR_EXPRESSION "WARNING: at level;Abort")
  # The ridge next to the outflow face (|dh/dx| up to 0.82 there) gives the warning ...
  add_test_abort(TerrainFile_SteepOutflowWarns ${_tf_dir} TerrainFileChecks.i
                 "WARNING: at level 0 the terrain slope \\|grad h\\| reaches 0\\.[78][0-9]* within 2 cells of the xhi face \\(Outflow\\)"
                 "erf.terrain_file_name=ridge_outflow.txt")
  set_tests_properties(TerrainFile_SteepOutflowWarns PROPERTIES FAIL_REGULAR_EXPRESSION "xlo face;Abort")
  # ... but not next to a wall, nor with a steep-terrain option on (the runs must finish):
  # erf.diffusive_dt_limit, and erf.smag2d_kh_cap with Smagorinsky2D
  add_test_abort(TerrainFile_SteepWallQuiet ${_tf_dir} TerrainFileChecks.i
                 "AMReX \\(.*\\) finalized"
                 "erf.terrain_file_name=ridge_outflow.txt xhi.type=SlipWall")
  add_test_abort(TerrainFile_SteepOptionQuiet ${_tf_dir} TerrainFileChecks.i
                 "AMReX \\(.*\\) finalized"
                 "erf.terrain_file_name=ridge_outflow.txt erf.diffusive_dt_limit=true erf.les_type=Smagorinsky erf.Cs=0.1")
  add_test_abort(TerrainFile_SteepSmag2DQuiet ${_tf_dir} TerrainFileChecks.i
                 "AMReX \\(.*\\) finalized"
                 "erf.terrain_file_name=ridge_outflow.txt erf.les_type=Smagorinsky2D erf.Cs=0.1 erf.smag2d_kh_cap=10")
  set_tests_properties(TerrainFile_SteepWallQuiet TerrainFile_SteepOptionQuiet TerrainFile_SteepSmag2DQuiet
                       PROPERTIES FAIL_REGULAR_EXPRESSION "WARNING: at level;Abort")
  # A fine level that reaches the outflow face only after a regrid: a box moving towards
  # xhi (x 200-400 m at the start, 700-900 m from t = 0.01 s on, so at the first regrid
  # whatever the time step) is checked when its grids change, not only at start-up
  add_test_abort(TerrainFile_SteepAfterRegrid ${_tf_dir} TerrainFileChecks.i
                 "WARNING: at level 1 the terrain slope \\|grad h\\| reaches 0\\.[78][0-9]* within 2 cells of the xhi face"
                 "erf.terrain_file_name=ridge_outflow.txt max_step=3 amr.max_level=1 erf.regrid_int=1 erf.refinement_indicators=box1 erf.box1.in_box_lo=200 0 erf.box1.in_box_hi=400 400 erf.box1.move_start_time=0 erf.box1.move_stop_time=0.01 erf.box1.move_speed_x=50000 erf.box1.move_speed_y=0")
  # A single row (ny = 1) is a profile constant in y, as the reader always allowed
  add_test_abort(TerrainFile_OneRow ${_tf_dir} TerrainFileChecks.i
                 "one y value: constant in y"
                 "erf.terrain_file_name=one_row.txt")
  set_tests_properties(TerrainFile_OneRow PROPERTIES FAIL_REGULAR_EXPRESSION "Abort")
  # The USGS layout: a valid file is summarized; a truncated extra line and a y that
  # changes within a row stop the run (the base reader accepted both)
  add_test_abort(TerrainFile_USGS_Summary ${_tf_dir} TerrainFileChecksUSGS.i
                 "x varies fastest, height n is at \\(x\\[n\\], y\\[n / nx\\]\\).*largest \\|dh/dx\\| 0\\.819[0-9]* at \\(325, 0\\)"
                 "erf.terrain_file_name_USGS=usgs_ridge.txt")
  set_tests_properties(TerrainFile_USGS_Summary PROPERTIES FAIL_REGULAR_EXPRESSION "Abort")
  add_test_abort(TerrainFile_Abort_USGSTruncated ${_tf_dir} TerrainFileChecksUSGS.i
                 "line 156 must hold exactly three numbers, x y height: '24.87 0'"
                 "erf.terrain_file_name_USGS=usgs_truncated.txt")
  add_test_abort(TerrainFile_Abort_USGSYInRow ${_tf_dir} TerrainFileChecksUSGS.i
                 "y changes within row 2 \\(line 40\\)"
                 "erf.terrain_file_name_USGS=usgs_y_in_row.txt")
endif()

#=============================================================================
# Moist initial temperature and qv perturbations (#4621, #4622)
#
# BOMEX, GATE and RICO perturb the temperature at fixed pressure by changing the density
# and holding rho*theta, and add any qv perturbation on the new density
# (Source/Prob/ERF_MoistPerturbation.H). Each test writes the initial state of the case's
# deck (16 x 16 x 100 cells) once per option set given and hands the plotfiles to a check:
#  - *_KeepsQv: without and with one temperature perturbation, qv and pressure must agree
#    cell by cell while density changes (Tests/check_perturbation_keeps.py). Before the
#    fix rho*qv was left alone: qv changed by 2-3e-4 of itself and pressure by about 1 Pa.
#  - GATE_SineT_KeepsRandomQv: the random qv perturbation alone and with the sinusoidal
#    temperature one: qv must be the same (the temperature does not move it).
#  - *_TandQv_KeepsT: the random T perturbation alone and with the sinusoidal qv one: T must
#    be the same (the density is found at the pressure of the new qv, so T = T + dT).
#    prob.pert_ref_height = 5000 m, above the 4000 m top, puts the T perturbation in every
#    cell: where qv alone is perturbed the density is kept and T moves, as before.
#    BOMEX has no sinusoidal perturbation and no such test.
# Runs compared with each other must draw the same number of random values per cell.
#  - *_Sum: no perturbation, each of two alone, and both: the change from both must be the
#    sum of the two (Tests/check_perturbation_sum.py), for the random and sinusoidal
#    temperature perturbations (temp) and for the random and sinusoidal qv ones (qv).
#    RICO used to start the sinusoidal ones from the unperturbed state and drop the
#    random ones.
# Each run's options are one argument; "base" means no perturbation at all.
#=============================================================================
function(add_test_moist_pert TEST_NAME CASE_DIR INPUT_FILE CHECKER CHECK_ARGS)
    # setup_test copies test_files/<TEST_FILES_DIR>; the decks live in Exec/CanonicalTests
    set(TEST_FILES_DIR "../../Exec/CanonicalTests/${CASE_DIR}")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_off "prob.T_0_Pert_Mag=0 prob.qv_0_Pert_Mag=0 prob.pert_deltaT=0 prob.pert_deltaQV=0 prob.U_0_Pert_Mag=0 prob.V_0_Pert_Mag=0 prob.pert_deltaU=0 prob.pert_deltaV=0")
    set(_run "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_FILE} max_step=0 erf.plot_int_1=1 erf.check_int=-1 'amr.n_cell=16 16 100' 'amr.max_grid_size=8 8 100' 'erf.plot_vars_1=density pressure qv temp' ${_off}")
    set(_cmd "")
    set(_plts "")
    set(_logs "")
    set(_i 0)
    foreach(_opts IN LISTS ARGN)
        if("${_opts}" STREQUAL "base")
            set(_opts "")
        endif()
        string(APPEND _cmd "${_run} ${_opts} erf.plot_file_1=run${_i}_ > ${CURRENT_TEST_BINARY_DIR}/run${_i}.log 2>&1 && ")
        list(APPEND _plts "${CURRENT_TEST_BINARY_DIR}/run${_i}_00000")
        list(APPEND _logs "${CURRENT_TEST_BINARY_DIR}/run${_i}.log")
        math(EXPR _i "${_i} + 1")
    endforeach()
    string(REPLACE ";" " " _plts "${_plts}")
    add_test(${TEST_NAME} sh -c
      "${_cmd}${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/${CHECKER} ${_plts} ${CHECK_ARGS}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_logs}")
endfunction(add_test_moist_pert)

if(NOT WIN32 AND ERF_TEST_PYTHON)
  if(ERF_PRECISION STREQUAL "SINGLE")
    set(_mp_tol "--tol 1e-5")
    set(_mp_sum_tol "--tol 1e-2")
  else()
    set(_mp_tol "--tol 1e-12")
    set(_mp_sum_tol "--tol 1e-9")
  endif()
  set(_keeps "--same qv pressure --differ density ${_mp_tol}")
  set(_k check_perturbation_keeps.py)
  set(_s check_perturbation_sum.py)
  add_test_moist_pert(BOMEX_RandomT_KeepsQv Bomex inputs_bomex           ${_k} "${_keeps}" base "prob.T_0_Pert_Mag=0.1")
  add_test_moist_pert(GATE_RandomT_KeepsQv  GATE  inputs_Kessler_regtest ${_k} "${_keeps}" base "prob.T_0_Pert_Mag=0.1")
  add_test_moist_pert(GATE_SineT_KeepsQv    GATE  inputs_Kessler_regtest ${_k} "${_keeps}" base "prob.pert_deltaT=0.1")
  add_test_moist_pert(RICO_RandomT_KeepsQv  RICO  inputs_Kessler_regtest ${_k} "${_keeps}" base "prob.T_0_Pert_Mag=0.1")
  add_test_moist_pert(RICO_SineT_KeepsQv    RICO  inputs_Kessler_regtest ${_k} "${_keeps}" base "prob.pert_deltaT=0.1")
  add_test_moist_pert(GATE_SineT_KeepsRandomQv GATE inputs_Kessler_regtest ${_k} "--same qv --differ density ${_mp_tol}"
                      "prob.qv_0_Pert_Mag=2.5e-5" "prob.qv_0_Pert_Mag=2.5e-5 prob.pert_deltaT=0.1")
  # T and qv perturbed together: T is T + dT, as with the T perturbation alone (the density
  # is found at the pressure of the new qv), while qv differs
  # (the qv perturbation is the sinusoidal one: a second random draw per cell would change
  # the random T of the cells drawn after it)
  foreach(_case GATE RICO)
    add_test_moist_pert(${_case}_TandQv_KeepsT ${_case} inputs_Kessler_regtest ${_k} "--same temp --differ qv ${_mp_tol}"
                        "prob.T_0_Pert_Mag=0.1 prob.pert_ref_height=5000"
                        "prob.T_0_Pert_Mag=0.1 prob.pert_ref_height=5000 prob.pert_deltaQV=2.5e-5")
    add_test_moist_pert(${_case}_RandomAndSineT_Sum ${_case} inputs_Kessler_regtest ${_s} "--vars temp ${_mp_sum_tol}"
                        base "prob.T_0_Pert_Mag=0.1" "prob.pert_deltaT=0.1" "prob.T_0_Pert_Mag=0.1 prob.pert_deltaT=0.1")
    add_test_moist_pert(${_case}_RandomAndSineQv_Sum ${_case} inputs_Kessler_regtest ${_s} "--vars qv ${_mp_sum_tol}"
                        base "prob.qv_0_Pert_Mag=2.5e-5" "prob.pert_deltaQV=2.5e-5" "prob.qv_0_Pert_Mag=2.5e-5 prob.pert_deltaQV=2.5e-5")
  endforeach()
endif()

#=============================================================================
# Anelastic advection of the slow scalars (Exec/RegTests/AnelasticScalarAdvection)
#
# AdvectionSrcForScalars expects the momenta that advect the scalars with their face areas
# and map factors, and with Omega in the vertical.  Each test runs a deck and passes its
# plotfile to a check script against an exact answer: the drift U t of a blob on every level
# (Fitted, Stretched), the drift U t m / dx with map factors and the compressible run as a
# reference (MapFactor), or a uniform scalar and theta that stay uniform over a hill (Hill).
# Multigrid solves the projection in the cases that need no FFT build, so they run in CI.
# The plotfile reader, Exec/Tools/erf_plotfile.py, is written for double precision.
#=============================================================================
function(add_test_anelastic_scalar_advection TEST_NAME INPUT_FILE NSTEPS)
    cmake_parse_arguments(ARG "" "REFERENCE_INPUT;RUNTIME_OPTIONS" "CHECK" ${ARGN})
    set(_case_dir ${PROJECT_SOURCE_DIR}/Exec/RegTests/AnelasticScalarAdvection)
    set(_binary_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${_binary_dir})
    if(ERF_ENABLE_MPI)
        set(NP ${ERF_TEST_NRANKS})
        set(_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} ${NP} ${MPIEXEC_PREFLAGS}")
    else()
        set(NP 1)
        set(_mpi "")
    endif()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    string(LENGTH "${NSTEPS}" _len)
    math(EXPR _pad "5 - ${_len}")
    string(REPEAT "0" ${_pad} _zeros)
    set(_step "${_zeros}${NSTEPS}")
    set(_options "max_step=${NSTEPS} erf.plot_int_1=${NSTEPS} erf.check_int=-1 ${ARG_RUNTIME_OPTIONS}")
    set(_log ${_binary_dir}/${TEST_NAME}.log)
    # Remove the plotfiles of an earlier pass, so a run that stops early cannot be checked
    # against them, and show the end of the log of a run that fails
    set(_run "${_mpi} ${TEST_EXE} ${_case_dir}/${INPUT_FILE} ${_options} erf.plot_file_1=plt > ${_log} 2>&1 || ( tail -n 40 ${_log} && false )")
    set(_clean "${_binary_dir}/plt*")
    set(_plotfiles "${_binary_dir}/plt${_step}")
    if(ARG_REFERENCE_INPUT)
        set(_run "( ${_mpi} ${TEST_EXE} ${_case_dir}/${ARG_REFERENCE_INPUT} ${_options} erf.plot_file_1=ref_plt > ${_log}.ref 2>&1 || ( tail -n 40 ${_log}.ref && false ) ) && ${_run}")
        set(_clean "${_clean} ${_binary_dir}/ref_plt*")
        set(_plotfiles "${_plotfiles} ${_binary_dir}/ref_plt${_step}")
    endif()
    list(JOIN ARG_CHECK " " _check)
    string(REPLACE "PLOTFILES" "${_plotfiles}" _check "${_check}")
    add_test(${TEST_NAME} sh -c
        "rm -rf ${_clean} && ${_run} && ${ERF_TEST_PYTHON} ${_case_dir}/${_check}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${_binary_dir}/"
        LABELS "regression;anelastic" ATTACHED_FILES_ON_FAIL "${_log}")
endfunction(add_test_anelastic_scalar_advection)

if(NOT WIN32 AND ERF_TEST_PYTHON AND ERF_PRECISION STREQUAL "DOUBLE")
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_MapFactor inputs_mapfac_anelastic 60
      REFERENCE_INPUT inputs_mapfac_compressible CHECK check_mapfac_parity.py PLOTFILES)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Fitted inputs_fitted 50
      CHECK check_scalar_centroid.py PLOTFILES)
  set(_hill_tol 1.0e-4)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill inputs_hill 30
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_tol})
  # Boxes split in z: the lowest and highest w-face of a box read the horizontal momenta from ghost faces
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_SplitZ inputs_hill 30
      RUNTIME_OPTIONS "amr.no_box_split_dir=-1 amr.max_grid_size_x=16 amr.max_grid_size_y=16 amr.max_grid_size_z=6 erf.timestepping_type=RK2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_tol} --require-z-split)
  # Map factors over terrain: the vertical flux carries 1 / (mf_mx mf_my) only where Omega is nonzero
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_MapFactor inputs_hill 30
      RUNTIME_OPTIONS "erf.test_mapfactor=true"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_tol})
  # Refined patches on the hill's flanks, 2 x 2 x 1, one-way and two-way coupled, through all of
  # z and stopping inside the domain in z.  Over each coarse step the fine fluxes through the
  # coarse/fine faces add up to the flux the coarse level's stages applied, in space and in time
  # (ERF_CoarseFineFaces.cpp), and two-way coupling averages the momenta down as mass fluxes, so
  # a uniform scalar and theta stay uniform to the projection's tolerance.  The tolerance is set
  # to 1e-12 so that its floor (1e-7 at the default 1e-6) does not hide a real departure:
  # measured 1.8e-11 at most.  Two-way used to depart by 2.2e-4 through all of z, and by 8.7e-3
  # stopping inside the domain in z (with a non-uniform flow), next to the patch.
  set(_hill_amr "amr.max_level=1 'amr.ref_ratio_vect=2 2 1' erf.refinement_indicators=box1 erf.box1.max_level=1 erf.poisson_reltol=1e-12 erf.poisson_abstol=1e-12")
  set(_hill_full "'erf.box1.in_box_lo_indices_crse=8 12 0' 'erf.box1.in_box_hi_indices_crse=19 23 11'")
  set(_hill_part "'erf.box1.in_box_lo_indices_crse=8 12 2' 'erf.box1.in_box_hi_indices_crse=19 23 8'")
  set(_hill_amr_tol 1.0e-9)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_TwoLevels inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_full} erf.coupling_type=OneWay"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_PartialDepth inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_part} erf.coupling_type=OneWay"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_TwoWay inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_full}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # Map factors that vary in space on level 0 (as if read from its init file), which the fine
  # level, having no file of its own, interpolates.  The fine map factors must be in place before
  # the initial projection, or the first step departs by ~1e-2 (erf-model/ERF#4905)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_TwoLevels_VaryingMapFactor inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_full} erf.coupling_type=OneWay erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_TwoWay_VaryingMapFactor inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_full} erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # The same with a patch that does not span the full depth: its coarse/fine faces in z take the
  # vertical flux Omega / (m_x m_y) from the coarse level, not Omega, or with the map factors varying
  # in a coarse column the level's boundary fluxes do not add up to zero (erf-model/ERF#4922)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_PartialDepth_VaryingMapFactor inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_part} erf.coupling_type=OneWay erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_PartialDepth_TwoWay_VaryingMapFactor inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_part} erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_PartialDepth_TwoWay inputs_hill 30
      RUNTIME_OPTIONS "${_hill_amr} ${_hill_part}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # Map factors that vary in space on a flat mesh with a refined level: through all of z and
  # stopping inside the domain in z (refined 2 x 2 x 2), on ConstantDz and StretchedDz, one-way
  # and two-way.  The coarse/fine faces take the coarse mass flux with the map factors in all
  # three directions (cf_flat_mapfac), and the average-down divides by the sum of the fine
  # volumes (fine_volume_average).  Measured 1.3e-11 at most; with the coarse/fine faces filled
  # from the coarse momenta instead, 8e-5 to 6e-4.
  set(_flat_amr "amr.max_level=1 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.poisson_reltol=1e-12 erf.poisson_abstol=1e-12 erf.test_mapfactor_amp=0.2")
  set(_flat_full "'amr.ref_ratio_vect=2 2 1' 'erf.box1.in_box_lo_indices_crse=8 12 0' 'erf.box1.in_box_hi_indices_crse=19 23 11'")
  set(_flat_part "'amr.ref_ratio_vect=2 2 2' 'erf.box1.in_box_lo_indices_crse=8 12 2' 'erf.box1.in_box_hi_indices_crse=19 23 8'")
  set(_flat_sdz "erf.initial_dz=20.0 erf.grid_stretching_ratio=1.2")
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_TwoLevels_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_flat_amr} ${_flat_full} erf.coupling_type=OneWay"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_PartialDepth_TwoWay_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_flat_amr} ${_flat_part}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Stretched_PartialDepth_TwoWay_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_flat_amr} ${_flat_part} ${_flat_sdz}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # A refined level whose boxes make an L, not a rectangle (amr.grid_eff = 1 keeps the two
  # boxes apart).  The FFT solvers and MLTerrainPoisson need a rectangle; on a flat mesh such a
  # level is projected with MLABecLaplacian (solve_with_flat_mlmg).  One-way: measured 1.3e-11 at
  # most; these stopped at the first projection before.
  set(_flat_l "amr.max_level=1 'amr.ref_ratio_vect=2 2 2' 'erf.refinement_indicators=box1 box2' erf.box1.max_level=1 erf.box2.max_level=1 'erf.box1.in_box_lo_indices_crse=8 12 2' 'erf.box1.in_box_hi_indices_crse=19 23 8' 'erf.box2.in_box_lo_indices_crse=8 4 2' 'erf.box2.in_box_hi_indices_crse=15 11 8' amr.grid_eff=1.0 erf.coupling_type=OneWay erf.poisson_reltol=1e-12 erf.poisson_abstol=1e-12")
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_LShaped_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_flat_l} erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # The same L, two-way.  The coarse/fine faces next to the corner where the two boxes meet are
  # filled with tangential slopes from the coarse faces around them, and there one of those lies
  # inside the region the level covers, which the two-way average-down overwrites: without leaving
  # it out of the slope (cf_interp_face_reg) each coarse step started with a divergence of 3e-6 at
  # the corner, and the scalar drifted by 1.3e-6
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_LShaped_TwoWay inputs_flat 30
      RUNTIME_OPTIONS "${_flat_l} erf.coupling_type=TwoWay"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # A staircase in z, two-way: two boxes side by side in x, the second stopping lower, so the
  # level's top steps down.  The coarse/fine z-faces on the lower top next to the step take their
  # x-slope from a coarse z-face inside the taller box, the same corner as the L's in a vertical
  # plane: 5.6e-7 without cf_interp_face_reg leaving it out, 8.2e-12 with it (one-way 8.3e-12)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_ZStaircase_TwoWay inputs_flat 30
      RUNTIME_OPTIONS "amr.max_level=1 'amr.ref_ratio_vect=2 2 2' 'erf.refinement_indicators=box1 box2' erf.box1.max_level=1 erf.box2.max_level=1 'erf.box1.in_box_lo_indices_crse=8 12 2' 'erf.box1.in_box_hi_indices_crse=19 23 8' 'erf.box2.in_box_lo_indices_crse=20 12 2' 'erf.box2.in_box_hi_indices_crse=27 23 5' amr.grid_eff=1.0 erf.coupling_type=TwoWay erf.poisson_reltol=1e-12 erf.poisson_abstol=1e-12"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # A refined level one cell wide in the periodic y direction (ratio 1 in y).  The y-faces at
  # j = 0 and j = 1 are periodic images of each other; the coarse/fine mask used to take j = 1
  # for a coarse/fine face and fill it from the coarse level, and the y-fluxes no longer
  # canceled (issue 5336).  One-way: measured 6.3e-12; 6.8e-4 before.
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_OneCellWide inputs_flat 30
      RUNTIME_OPTIONS "amr.max_level=1 'amr.ref_ratio_vect=2 1 2' 'amr.n_cell=32 1 12' amr.blocking_factor=1 'geometry.prob_lo=-1280. -40. 0.' 'geometry.prob_hi=1280. 40. 791.6' erf.refinement_indicators=box1 erf.box1.max_level=1 'erf.box1.in_box_lo_indices_crse=8 0 2' 'erf.box1.in_box_hi_indices_crse=19 0 8' erf.coupling_type=OneWay erf.poisson_reltol=1e-12 erf.poisson_abstol=1e-12"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # A refined level of two boxes that meet across the periodic x boundary, one at each end of x:
  # one region, solved with multigrid on the periodic Geometry.  Before, multigrid solved each box
  # alone, with a zero-flux face at the boundary (the scalar departed from uniform), and the FFT
  # paths stopped.
  set(_flat_wrap "amr.max_level=1 'amr.ref_ratio_vect=2 2 2' 'erf.refinement_indicators=box1 box2' erf.box1.max_level=1 erf.box2.max_level=1 'erf.box1.in_box_lo_indices_crse=0 12 2' 'erf.box1.in_box_hi_indices_crse=7 23 8' 'erf.box2.in_box_lo_indices_crse=24 12 2' 'erf.box2.in_box_hi_indices_crse=31 23 8' amr.grid_eff=1.0 erf.coupling_type=OneWay erf.poisson_reltol=1e-12 erf.poisson_abstol=1e-12")
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_PeriodicWrap inputs_flat 30
      RUNTIME_OPTIONS "${_flat_wrap}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # The other anelastic integrator (the default is RK2)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_MidPoint inputs_hill 30
      RUNTIME_OPTIONS "erf.timestepping_type=MidPoint"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_tol})
  # A wind that varies in time, for both integrators: the error is second order in dt
  # (measured 0.072 m at dt = 0.4 s; with the momenta of the end of each stage it was 3.4 m)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Inertial_RK2 inputs_inertial 40
      RUNTIME_OPTIONS "erf.timestepping_type=RK2"
      CHECK check_inertial_drift.py PLOTFILES)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Inertial_MidPoint inputs_inertial 40
      RUNTIME_OPTIONS "erf.timestepping_type=MidPoint"
      CHECK check_inertial_drift.py PLOTFILES)
  # The same with an EB plane that cuts layer k = 1, checked in the cut layer and a full one
  # (measured 0.074 m at dt = 0.4 s for both; RK2 was 3.4 m when the EB redistribution step
  # replaced the Heun average of the second stage with old + dt R2)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Inertial_EB_RK2 inputs_inertial_eb 40
      RUNTIME_OPTIONS "erf.timestepping_type=RK2"
      CHECK check_inertial_drift.py PLOTFILES --layers 1 2)
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Inertial_EB_MidPoint inputs_inertial_eb 40
      RUNTIME_OPTIONS "erf.timestepping_type=MidPoint"
      CHECK check_inertial_drift.py PLOTFILES --layers 1 2)
  # The time step from erf.cfl with map factors
  add_test_anelastic_scalar_advection(AnelasticScalarAdvection_CFL_MapFactor inputs_mapfac_anelastic 5
      RUNTIME_OPTIONS "erf.fixed_dt=-1 erf.cfl=0.5 erf.change_max=100"
      CHECK check_cfl_dt.py PLOTFILES)
  if(ERF_ENABLE_FFT)
    # A stretched mesh without terrain has only the FFT projection
    add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Stretched inputs_stretched 50
        CHECK check_scalar_centroid.py PLOTFILES)
    # The default projection on a terrain-fitted mesh, FFT-preconditioned GMRES
    add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Hill_GmresFFT inputs_hill 30
        RUNTIME_OPTIONS "erf.terrain_poisson_solver=gmres_fft"
        CHECK check_uniform_scalar.py PLOTFILES ${_hill_tol})
    # The L-shaped refined level on a stretched mesh (level 0 uses the hybrid FFT)
    add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Stretched_LShaped inputs_flat 30
        RUNTIME_OPTIONS "${_flat_l} ${_flat_sdz}"
        CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
    # The refined level across the periodic boundary (see above), where level 0 uses the FFT
    add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Flat_PeriodicWrap_FFT inputs_flat 30
        RUNTIME_OPTIONS "${_flat_wrap} erf.use_fft=true"
        CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
    add_test_anelastic_scalar_advection(AnelasticScalarAdvection_Stretched_PeriodicWrap inputs_flat 30
        RUNTIME_OPTIONS "${_flat_wrap} ${_flat_sdz}"
        CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  endif()

  # The pseudo-incompressible projection, div(rho0 theta0 u) = 0, solves div(beta grad phi) with
  # beta = rho0 theta0 / rho on the faces, through the terrain Poisson solver on every mesh
  # without EB (and the b coefficient with EB).  These decks have no gravity, so theta0 is
  # uniform (prob.T_0 = 300 where a deck sets 1, so that beta is not one) and the constraint is
  # the anelastic one: each case must pass the same check as its anelastic counterpart.
  set(_pi "erf.compressibility_type=PseudoIncompressible")
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Fitted inputs_fitted 50
      RUNTIME_OPTIONS "${_pi}"
      CHECK check_scalar_centroid.py PLOTFILES)
  # No FFT needed: a stretched mesh is projected with the terrain Poisson solver
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Stretched inputs_stretched 50
      RUNTIME_OPTIONS "${_pi} erf.use_fft=false"
      CHECK check_scalar_centroid.py PLOTFILES)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Hill inputs_hill 30
      RUNTIME_OPTIONS "${_pi}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_tol})
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Hill_TwoWay inputs_hill 30
      RUNTIME_OPTIONS "${_pi} ${_hill_amr} ${_hill_full}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level)
  # Map factors that vary in space, two-way, over terrain and on the flat meshes (see the anelastic
  # cases above).  A pseudo-incompressible level evolves rho with the fluxes of rho S, so the
  # scalar stays uniform whatever the divergence: the density is checked too (it drifted 1.8e-4
  # on the flat meshes when the average-down divided by N times the coarse volume)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Hill_TwoWay_VaryingMapFactor inputs_hill 30
      RUNTIME_OPTIONS "${_pi} ${_hill_amr} ${_hill_full} erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Flat_PartialDepth_TwoWay_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_pi} ${_flat_amr} ${_flat_part}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Stretched_PartialDepth_TwoWay_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_pi} ${_flat_amr} ${_flat_part} ${_flat_sdz}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  # The L-shaped refined level (see the anelastic case above)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Flat_LShaped inputs_flat 30
      RUNTIME_OPTIONS "${_pi} ${_flat_l}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Stretched_LShaped_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_pi} ${_flat_l} ${_flat_sdz} erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  # The refined level across the periodic boundary (see the anelastic case above)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Flat_PeriodicWrap inputs_flat 30
      RUNTIME_OPTIONS "${_pi} ${_flat_wrap}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Stretched_PeriodicWrap_VaryingMapFactor inputs_flat 30
      RUNTIME_OPTIONS "${_pi} ${_flat_wrap} ${_flat_sdz} erf.test_mapfactor_amp=0.2"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Inertial_RK2 inputs_inertial 40
      RUNTIME_OPTIONS "${_pi} erf.timestepping_type=RK2 prob.T_0=300"
      CHECK check_inertial_drift.py PLOTFILES)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Inertial_EB_RK2 inputs_inertial_eb 40
      RUNTIME_OPTIONS "${_pi} erf.timestepping_type=RK2 prob.T_0=300"
      CHECK check_inertial_drift.py PLOTFILES --layers 1 2)
  if(ERF_ENABLE_FFT)
    add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Hill_GmresFFT inputs_hill 30
        RUNTIME_OPTIONS "${_pi} erf.terrain_poisson_solver=gmres_fft"
        CHECK check_uniform_scalar.py PLOTFILES ${_hill_tol})
  endif()
  # A refined level over the hill that stops inside the domain in z: its top and bottom faces take
  # the coarse Omega(rho u), which beta multiplies as on its side faces.  These stopped at the
  # first projection before.
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Hill_PartialDepth inputs_hill 30
      RUNTIME_OPTIONS "${_pi} ${_hill_amr} ${_hill_part} erf.coupling_type=OneWay"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
  add_test_anelastic_scalar_advection(PseudoIncompressibleScalarAdvection_Hill_PartialDepth_TwoWay inputs_hill 30
      RUNTIME_OPTIONS "${_pi} ${_hill_amr} ${_hill_part}"
      CHECK check_uniform_scalar.py PLOTFILES ${_hill_amr_tol} --require-level --density)
endif()

#=============================================================================
# erf.sample_line is a LineSampler of full-depth columns on level 0: its logs must agree
# with erf.do_line_sampling text output of the same columns (test_files/SampleLine)
#=============================================================================
if(NOT WIN32 AND ERF_TEST_PYTHON)
  function(add_test_sample_line TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    # Remove the logs and text files of an earlier pass: both are appended to
    add_test(${TEST_NAME} sh -c
        "rm -f col_a col_b dls_a.* dls_b.* && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${ERF_TEST_PYTHON} check_sample_line.py col_a:dls_a col_b:dls_b")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
  endfunction(add_test_sample_line)
  add_test_sample_line(SampleLine)

  # Vertical lines given by real coordinates over a hill, by height above sea level and above
  # the ground: each must sample the cells that hold its heights, and write their heights
  function(add_test_line_sampling_terrain TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    set(_lines "top:16:16:0:300 far:0:0:0:300 top_high:16:16:150:420 across:x:16:150")
    set(_agl "erf.sample_line_z_agl=1 erf.plot_file_1=agl_plt 'erf.sample_line_name=agl_top agl_far agl_top_high agl_across'")
    set(_check "ERF_TOOLS=${PROJECT_SOURCE_DIR}/Exec/Tools ${ERF_TEST_PYTHON} check_line_heights.py")
    add_test(${TEST_NAME} sh -c
        "rm -rf plt0* agl_plt0* top.* far.* top_high.* across.* agl_top.* agl_far.* agl_top_high.* agl_across.* && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${_check} plt00001 0 '' ${_lines} && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i ${_agl} > ${_log}.agl 2>&1 || ( tail -n 40 ${_log}.agl && false ) ) && ${_check} agl_plt00001 1 agl_ ${_lines}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
  endfunction(add_test_line_sampling_terrain)
  add_test_line_sampling_terrain(LineSamplingTerrain)

  # The physical height written with plane samples and subvolumes (erf.plane_sampling_vars and
  # erf.subvol_sampling_vars z_phys). Over the hill on a stretched mesh it is written without
  # being asked for, and a vertical and a horizontal plane and a subvolume must hold the 3D
  # plotfile's z_phys and theta, interpolated across each plane as the plane sampler does. On
  # moving terrain the planes must hold the heights at the end of the step, as the plotfile does.
  # With constant dz a horizontal plane's z_phys (asked for as z) is its height, and a
  # subvolume holds z_phys only when asked for it (check_plane_heights.py)
  function(add_test_plane_sampling_heights TEST_NAME)
    set(TEST_FILES_DIR LineSamplingTerrain)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    set(_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files)
    set(_check "${ERF_TEST_PYTHON} ${CMAKE_CURRENT_SOURCE_DIR}/check_plane_heights.py")
    set(_off "erf.do_line_sampling=0 erf.do_plane_sampling=1 erf.plane_sampling_vars=theta erf.check_int=-1")
    set(_hill "${_off} max_step=1 erf.plane_sampling_interval=1 erf.plot_file_1=hplt 'erf.plot_vars_1=theta z_phys' 'erf.sample_plane_dir=0 2' 'erf.sample_plane_name=hx hz' 'erf.sample_plane_lo=20 -1280 0 -1280 -1280 150' 'erf.sample_plane_hi=20 1280 791.6 1280 1280 150' erf.subvol_file=hsub erf.subvol_int=1 erf.subvol_sampling_vars=theta 'erf.subvol.origin=-640 -640 0' 'erf.subvol.nxnynz=8 8 4' 'erf.subvol.dxdydz=80 80 65.96666666666667'")
    set(_moving "${_off} max_step=2 erf.plane_sampling_interval=2 erf.plot_file_1=mplt erf.plot_int_1=2 'erf.plot_vars_1=theta z_phys' 'erf.sample_plane_dir=0 2' 'erf.sample_plane_name=mx mz' 'erf.sample_plane_lo=51 0 0 0 0 100' 'erf.sample_plane_hi=51 40 400 200 40 100'")
    set(_flat "${_off} max_step=1 erf.plane_sampling_interval=1 'erf.plane_sampling_vars=theta z' erf.sample_plane_dir=2 erf.sample_plane_name=fz 'erf.sample_plane_lo=0 0 100' 'erf.sample_plane_hi=256 256 100' erf.subvol_file=fsub erf.subvol_int=1 erf.subvol_sampling_vars=theta 'erf.subvol.origin=0 0 0' 'erf.subvol.nxnynz=4 4 4' 'erf.subvol.dxdydz=16 16 16'")
    # Remove the output of an earlier pass, so a run that stops writing cannot pass on old files
    add_test(${TEST_NAME} sh -c
        "rm -rf hplt0* hx_* hz_* hsub_* mplt0* mx_* mz_* fz_* fsub_* && ( ${MPI_COMMANDS} ${TEST_EXE} LineSamplingTerrain.i ${_hill} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${_check} --plt hplt00001 --plane hx_step_00001:0:20 --plane hz_step_00001:2:150 --subvol hsub_0_00001:8:8:0 --names hx_step_00001:theta,z_phys --names hsub_0_00001:theta,z_phys && ( ${MPI_COMMANDS} ${TEST_EXE} ${_src}/MovingTerrain_nosub/MovingTerrain_nosub.i ${_moving} > ${_log}.moving 2>&1 || ( tail -n 40 ${_log}.moving && false ) ) && ${_check} --plt mplt00002 --plane mx_step_00002:0:51 --plane mz_step_00002:2:100 && ( ${MPI_COMMANDS} ${TEST_EXE} ${_src}/SampleLine/SampleLine.i ${_flat} > ${_log}.flat 2>&1 || ( tail -n 40 ${_log}.flat && false ) ) && ${_check} --flat-plane fz_step_00001:100 --names fz_step_00001:theta,z_phys --no-names fsub_0_00001:z_phys")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log};${_log}.moving;${_log}.flat")
  endfunction(add_test_plane_sampling_heights)
  add_test_plane_sampling_heights(PlaneSamplingHeights)

  # Lines interpolated to requested heights over the same hill (erf.sample_line_interp): four
  # vertical lines at given heights and a horizontal one at a constant height across the hill,
  # partly below the ground, by height above sea level and above the ground; each sample must
  # be the plotfile's rhoadv_0 interpolated in height in its column (check_line_interp.py)
  function(add_test_line_sampling_interp TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    set(_lines "tower:16:16:0:280:15 far:0:0:0:280:15 high:16:16:600:790:5 one:16:16:150:150:1 across:x:16:50")
    set(_agl "erf.sample_line_z_agl=1 erf.plot_file_1=agl_plt 'erf.sample_line_name=agl_tower agl_far agl_high agl_one agl_across'")
    set(_check "ERF_TOOLS=${PROJECT_SOURCE_DIR}/Exec/Tools ${ERF_TEST_PYTHON} check_line_interp.py")
    set(_names "tower far high one across agl_tower agl_far agl_high agl_one agl_across")
    add_test(${TEST_NAME} sh -c
        "rm -rf plt0* agl_plt0* plt_line_lev* && for n in ${_names}; do rm -f $n.*; done && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${_check} plt00001 0 '' -9999 ${_lines} && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i ${_agl} > ${_log}.agl 2>&1 || ( tail -n 40 ${_log}.agl && false ) ) && ${_check} agl_plt00001 1 agl_ -9999 ${_lines}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
  endfunction(add_test_line_sampling_interp)
  add_test_line_sampling_interp(LineSamplingInterp)

  # The same lines with a full-depth refined level over the hill (level-1 cells 24..39 in x and
  # y): the three lines over the hill top must be sampled on level 1, with its own ground, and
  # the two that leave it on level 0
  function(add_test_line_sampling_interp_two_level TEST_NAME)
    set(TEST_FILES_DIR LineSamplingInterp)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    set(_amr "amr.max_level=1 amr.ref_ratio_vect=2 2 1 erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo_indices=24 24 0 erf.box1.in_box_hi_indices=39 39 11")
    set(_lines "tower@1:33:33:0:280:15 far:0:0:0:280:15 high@1:33:33:600:790:5 one@1:33:33:150:150:1 across:x:16:50")
    set(_agl "erf.sample_line_z_agl=1 erf.plot_file_1=agl_plt 'erf.sample_line_name=agl_tower agl_far agl_high agl_one agl_across'")
    set(_check "ERF_TOOLS=${PROJECT_SOURCE_DIR}/Exec/Tools ${ERF_TEST_PYTHON} check_line_interp.py")
    set(_names "tower far high one across agl_tower agl_far agl_high agl_one agl_across")
    add_test(${TEST_NAME} sh -c
        "rm -rf plt0* agl_plt0* plt_line_lev* && for n in ${_names}; do rm -f $n.*; done && ( ${MPI_COMMANDS} ${TEST_EXE} LineSamplingInterp.i ${_amr} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${_check} plt00001 0 '' -9999 ${_lines} && ( ${MPI_COMMANDS} ${TEST_EXE} LineSamplingInterp.i ${_amr} ${_agl} > ${_log}.agl 2>&1 || ( tail -n 40 ${_log}.agl && false ) ) && ${_check} agl_plt00001 1 agl_ -9999 ${_lines}")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
  endfunction(add_test_line_sampling_interp_two_level)
  add_test_line_sampling_interp_two_level(LineSamplingInterp_TwoLevel)

  # Line and plane sampling with EB terrain (#4977): covered cells are written as
  # erf.sampling_covered_value, in a column through the top of the hill (the lowest 14 of
  # its 86 cells are covered; as an erf.sample_line log and as do_line_sampling text) and in
  # a plane through its flanks. amr.max_level = 1 but the fine level is never made, so its
  # EB factory and its heights do not exist and must not be read.
  function(add_test_eb_sampling TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    set(_check "ERF_TOOLS=${PROJECT_SOURCE_DIR}/Exec/Tools ${ERF_TEST_PYTHON} check_eb_sampling.py")
    # Remove the logs, text files and planes of an earlier pass: the logs and text files are
    # appended to
    add_test(${TEST_NAME} sh -c
        "rm -rf col_top line_top.* plt_line_lev* plane_z30_* && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${_check} col_top 86 14 plane_z30_step_00002 line_top")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
  endfunction(add_test_eb_sampling)
  add_test_eb_sampling(EBSampling_UnpopulatedLevel)

  # Line coordinates of a level made by a regrid after the start: level 1 is made by the
  # regrid after step 1, so plt_line_lev1.zcc must then be written, one row of the 32 cell
  # centers of the level-1 column, and the line sampled on level 1 from step 2
  function(add_test_line_sampling_regrid_coords TEST_NAME)
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)
    set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
    # Remove the text files of an earlier pass: they are appended to
    add_test(${TEST_NAME} sh -c
        "rm -f col.* plt_line_lev* && ( ${MPI_COMMANDS} ${TEST_EXE} ${TEST_NAME}.i > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${ERF_TEST_PYTHON} check_line_zcc.py plt_line_lev1.zcc 32 8 col.x_velocity 1")
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression" ATTACHED_FILES_ON_FAIL "${_log}")
  endfunction(add_test_line_sampling_regrid_coords)
  add_test_line_sampling_regrid_coords(LineSampling_RegridCoords)
endif()

# Line sampling: a line must run along sample_line_dir, and a line placed by height is not
# supported with moving terrain (lines given by indices are)
add_test_abort(LineSampling_Abort_NotAxisAligned ${CMAKE_CURRENT_SOURCE_DIR}/test_files/SampleLine SampleLine.i
               "Line 0 of erf.sample_line_lo/hi is not along erf.sample_line_dir"
               "erf.sample_line_hi=4 4 15 12 10 15")
add_test_abort(LineSampling_Abort_NotAxisAlignedReal ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineSamplingTerrain LineSamplingTerrain.i
               "Line 1 of erf.sample_line_lo/hi_real is not along erf.sample_line_dir"
               "erf.sample_line_hi_real=40. 40. 300. -1240. -1200. 300. 40. 40. 420. 1240. 40. 150.")
# erf.sample_line_interp interpolates to heights: not for lines given by cells, and a horizontal
# line has one sample per column
add_test_abort(LineSampling_Abort_InterpIndexLines ${CMAKE_CURRENT_SOURCE_DIR}/test_files/SampleLine SampleLine.i
               "erf.sample_line_interp needs lines given by heights"
               "erf.sample_line_interp=1")
add_test_abort(LineSampling_Abort_InterpHorizontalNpts ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineSamplingInterp LineSamplingInterp.i
               "Line 4 of erf.sample_line_interp is horizontal"
               "erf.sample_line_npts=15 15 5 1 3")
add_test_abort(LineSampling_Abort_MovingTerrain ${CMAKE_CURRENT_SOURCE_DIR}/test_files/MovingTerrain_nosub MovingTerrain_nosub.i
               "is not supported with erf.terrain_type = MovingFittedMesh"
               "erf.do_line_sampling=1 erf.line_sampling_interval=1 erf.sample_line_lo_real=50. 20. 0. erf.sample_line_hi_real=50. 20. 100. erf.sample_line_dir=2")

# Lines given by latitude and longitude need latitude/longitude arrays, and only one way of
# giving the lines may be used
add_test_abort(LineSampling_Abort_LatLonNoArrays ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU ScalarAdvectionUniformU.i
               "erf.sample_line_lo/hi_latlon need a run with latitude/longitude arrays"
               "erf.do_line_sampling=1 erf.line_sampling_interval=1 erf.sample_line_lo_latlon=40. -105. 0. erf.sample_line_hi_latlon=40. -105. 100. erf.sample_line_dir=2")
add_test_abort(LineSampling_Abort_SampleLineLatLonNoArrays ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU ScalarAdvectionUniformU.i
               "erf.sample_line_latlon needs a run with latitude/longitude arrays"
               "erf.sample_line_log=col erf.sample_line_latlon=40. -105.")
add_test_abort(SamplePoint_Abort_LatLonNoArrays ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU ScalarAdvectionUniformU.i
               "erf.sample_point_latlon needs a run with latitude/longitude arrays"
               "erf.sample_point_log=pt erf.sample_point_latlon=40. -105. 10.")
add_test_abort(SamplePoint_Abort_TwoForms ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU ScalarAdvectionUniformU.i
               "Specify only one of erf.sample_point, erf.sample_point_real or erf.sample_point_latlon"
               "erf.sample_point_log=pt erf.sample_point=1 1 1 erf.sample_point_real=1. 1. 1.")
add_test_abort(SamplePoint_Abort_IndexAGL ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU ScalarAdvectionUniformU.i
               "erf.sample_point_z_agl applies to erf.sample_point_real and erf.sample_point_latlon"
               "erf.sample_point_log=pt erf.sample_point=1 1 1 erf.sample_point_z_agl=true")
add_test_abort(SamplePoint_Abort_OutsideDomain ${CMAKE_CURRENT_SOURCE_DIR}/test_files/ScalarAdvectionUniformU ScalarAdvectionUniformU.i
               "erf.sample_point 0 is not a cell of the level-0 domain"
               "erf.sample_point_log=pt erf.sample_point=1 1 100000")
add_test_abort(LineSampling_Abort_LatLonAndIndices ${CMAKE_CURRENT_SOURCE_DIR}/test_files/SampleLine SampleLine.i
               "Specify only one of erf.sample_line_lo/hi, erf.sample_line_lo_real/hi_real or erf.sample_line_lo_latlon/hi_latlon"
               "erf.sample_line_lo_latlon=40. -105. 0. 40. -105. 0. erf.sample_line_hi_latlon=40. -105. 100. 40. -105. 100.")

# Lines given by latitude and longitude (#4979), on the rotated lat/lon grid of a generated
# wrfinput: a vertical line at a cell center, and lines along x and y whose hi ends are 0.4
# and 0.7 cells across them and are sampled along the cells through their lo ends. theta
# names the column of each sample; erf.sample_line_latlon must place its column at the
# profile's cell. The ends of a horizontal line 1.5 cells apart across it,
# and a vertical line whose ends differ in latitude, abort.
if(ERF_ENABLE_NETCDF AND NOT WIN32 AND ERF_TEST_PYTHON)
  execute_process(COMMAND "${ERF_TEST_PYTHON}" -c "import netCDF4, numpy"
                  RESULT_VARIABLE _line_latlon_python_status OUTPUT_QUIET ERROR_QUIET)
  if(_line_latlon_python_status EQUAL 0)
    function(add_test_line_sampling_latlon TEST_NAME EXPECTED_MESSAGE RUNTIME_OPTIONS)
      set(TEST_FILES_DIR LineSampling_LatLon)
      setup_test()
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      set(_run "${ERF_TEST_PYTHON} make_wrfinput.py && ${MPI_COMMANDS} ${TEST_EXE} LineSampling_LatLon.i amrex.call_addr2line=0 ${RUNTIME_OPTIONS} > ${_log} 2>&1")
      if("${EXPECTED_MESSAGE}" STREQUAL "")
        # The text files are appended to, so those of an earlier pass are removed
        add_test(${TEST_NAME} sh -c
            "rm -f prof.* ew.* ns.* col_ll && ( ${_run} || ( tail -n 40 ${_log} && false ) ) && ${ERF_TEST_PYTHON} check_line_latlon.py ${_log}")
        set_tests_properties(${TEST_NAME} PROPERTIES PROCESSORS ${NP})
      else()
        add_test(${TEST_NAME} sh -c "${_run}; cat ${_log}")
        set_tests_properties(${TEST_NAME} PROPERTIES PROCESSORS ${NP}
            PASS_REGULAR_EXPRESSION "${EXPECTED_MESSAGE}")
      endif()
      set_tests_properties(${TEST_NAME} PROPERTIES
          TIMEOUT 600 WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_line_sampling_latlon)
    add_test_line_sampling_latlon(LineSampling_LatLon "" "")
    add_test_line_sampling_latlon(LineSampling_Abort_LatLonAcross
        "Line 1 of erf.sample_line_lo/hi_latlon is not along erf.sample_line_dir"
        "erf.sample_line_hi_latlon=40.205500 -104.918150 750. 40.114000 -104.715650 250. 40.270100 -104.977440 250.")
    add_test_line_sampling_latlon(LineSampling_Abort_LatLonVertical
        "Line 0 of erf.sample_line_lo/hi_latlon is vertical"
        "erf.sample_line_hi_latlon=40.206500 -104.918150 750. 40.104100 -104.713450 250. 40.270100 -104.977440 250.")

    # erf.sample_point and its forms (#4978): each point's log must hold the conserved state of
    # the expected cell of the column through it, on a hill whose ground is 210 m under pt_a
    # and 510 m under pt_b, with 8 cells to a flat top at 800 m (see SamplePoint_LatLon.i)
    function(add_test_sample_point_latlon TEST_NAME RUNTIME_OPTIONS EXPECTED)
      set(TEST_FILES_DIR LineSampling_LatLon)
      setup_test()
      resolve_test_exe("" "erf_exec" TEST_EXE)
      set(_log ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log)
      # The logs are appended to, so those of an earlier pass are removed
      add_test(${TEST_NAME} sh -c
          "rm -f pt_a pt_b col_a col_b && ${ERF_TEST_PYTHON} make_wrfinput.py --hill && ( ${MPI_COMMANDS} ${TEST_EXE} SamplePoint_LatLon.i amrex.call_addr2line=0 ${RUNTIME_OPTIONS} > ${_log} 2>&1 || ( tail -n 40 ${_log} && false ) ) && ${ERF_TEST_PYTHON} check_sample_point.py ${EXPECTED}")
      set_tests_properties(${TEST_NAME} PROPERTIES
          TIMEOUT 600 PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;wrfinput" ATTACHED_FILES_ON_FAIL "${_log}")
    endfunction(add_test_sample_point_latlon)
    add_test_sample_point_latlon(SamplePoint_Index
        "erf.sample_point=10 20 3 25 5 6" "pt_a:col_a:3 pt_b:col_b:6")
    add_test_sample_point_latlon(SamplePoint_Real
        "erf.sample_point_real=10500. 20500. 560. 25500. 5500. 700." "pt_a:col_a:5 pt_b:col_b:5")
    add_test_sample_point_latlon(SamplePoint_RealAGL
        "erf.sample_point_real=10500. 20500. 50. 25500. 5500. 200. erf.sample_point_z_agl=true" "pt_a:col_a:1 pt_b:col_b:6")
    add_test_sample_point_latlon(SamplePoint_LatLonAGL
        "erf.sample_point_latlon=40.205500 -104.918150 250. 40.100500 -104.712650 200. erf.sample_point_z_agl=true" "pt_a:col_a:4 pt_b:col_b:6")
  else()
    message(STATUS "Skipping LineSampling_LatLon: Python netCDF4 and numpy are required")
  endif()
endif()

#=============================================================================
# Triply periodic (geometry.is_periodic = 1 1 1) anelastic regression tests
#=============================================================================
# An optional ninth argument "compressible" skips the checker's divU check.
function(add_test_triply_periodic_anelastic TEST_NAME SHIFT_X SHIFT_Y SHIFT_Z TOL COMMON_OPTIONS OPTIONS_A OPTIONS_B)
    set(check_mode "")
    if(ARGC GREATER 8)
        set(check_mode "${ARGV8}")
    endif()
    set(TEST_FILES_DIR "TriplyPeriodicAnelastic")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_input "${CURRENT_TEST_BINARY_DIR}/TriplyPeriodicAnelastic.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${test_input}"
        "-DCOMMON_OPTIONS=${COMMON_OPTIONS}"
        "-DOPTIONS_A=${OPTIONS_A}"
        "-DOPTIONS_B=${OPTIONS_B}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=$<TARGET_FILE:erf_triply_periodic_anelastic_check>"
        "-DPLOTFILE_A=${CURRENT_TEST_BINARY_DIR}/plt_a00010"
        "-DPLOTFILE_B=${CURRENT_TEST_BINARY_DIR}/plt_b00010"
        "-DSHIFT_X=${SHIFT_X}"
        "-DSHIFT_Y=${SHIFT_Y}"
        "-DSHIFT_Z=${SHIFT_Z}"
        "-DTOL=${TOL}"
        "-DCHECK_MODE=${check_mode}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunTriplyPeriodicAnelastic.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;anelastic"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log}.a;${test_simulation_log}.b;${test_checker_log}")
endfunction(add_test_triply_periodic_anelastic)

if(ERF_PRECISION STREQUAL "SINGLE")
    set(_tp_anelastic_poisson "erf.poisson_reltol=1.0e-5 erf.poisson_abstol=1.0e-6")
    set(_tp_anelastic_mlmg_tol "5.0e-4")
    set(_tp_anelastic_fft_tol  "5.0e-5")
else()
    set(_tp_anelastic_poisson "erf.poisson_reltol=1.0e-11 erf.poisson_abstol=1.0e-13")
    set(_tp_anelastic_mlmg_tol "1.0e-9")
    set(_tp_anelastic_fft_tol  "1.0e-11")
endif()

# Shift geometry.prob_lo and prob_hi by (3, 5, 7) cells of dx = 2*pi/16 on an 8-box
# (2x2x2) decomposition so vortex cores and shear layers cross both interior z-box seams
# and the periodic z = prob_lo[2] <-> prob_hi[2] boundary.
set(_tp_shifted_bounds "erf.plot_file_1=plt_b geometry.prob_lo=1.1780972450961725 1.9634954084936208 2.7488935718910691 geometry.prob_hi=7.4612825522757589 8.2466807156732073 9.0320788790706556")

add_test_triply_periodic_anelastic(AnelasticTriplyPeriodic_ShiftInvariance_MLMG
    3 5 7 "${_tp_anelastic_mlmg_tol}"
    "erf.use_fft=false ${_tp_anelastic_poisson}"
    "erf.plot_file_1=plt_a"
    "${_tp_shifted_bounds}")

# The same shift for a fully compressible run without acoustic substeps, which the dycore also
# treats as periodic in z.  When w on the bottom and top faces was held at its initial value, the
# shifted run put that lid through a different part of the vortex and the two runs differed.
# dt = 5e-4 s keeps the explicit acoustic Courant number near 0.45.
add_test_triply_periodic_anelastic(CompressibleTriplyPeriodic_ShiftInvariance
    3 5 7 "${_tp_anelastic_fft_tol}"
    "erf.compressibility_type=FullyCompressible erf.timestepping_type=RK3_NoSubstepping erf.fixed_dt=5.0e-4"
    "erf.plot_file_1=plt_a"
    "${_tp_shifted_bounds}"
    compressible)

if(ERF_ENABLE_FFT)
    add_test_triply_periodic_anelastic(AnelasticTriplyPeriodic_ShiftInvariance_FFT
        3 5 7 "${_tp_anelastic_fft_tol}"
        "erf.use_fft=true"
        "erf.plot_file_1=plt_a"
        "${_tp_shifted_bounds}")

    add_test_triply_periodic_anelastic(AnelasticTriplyPeriodic_FFT_MLMG_Parity
        0 0 0 "${_tp_anelastic_mlmg_tol}"
        "${_tp_anelastic_poisson}"
        "erf.plot_file_1=plt_a erf.use_fft=true"
        "erf.plot_file_1=plt_b erf.use_fft=false")
endif()

#=============================================================================
# Forced triply periodic anelastic HIT custom-forcing regression tests
#=============================================================================
function(add_test_hit_anelastic_forcing TEST_NAME DIV_TOL COMMON_OPTIONS)
    set(oneValueArgs FINAL_STEP CHECK_MODE FORCED_OPTIONS UNFORCED_OPTIONS)
    cmake_parse_arguments(HIT_TEST "" "${oneValueArgs}" "" ${ARGN})
    if("${HIT_TEST_FINAL_STEP}" STREQUAL "")
        set(HIT_TEST_FINAL_STEP "00005")
    endif()

    set(TEST_FILES_DIR "HITAnelasticForcing")
    setup_test()
    resolve_test_exe("" "erf_exec" TEST_EXE)

    set(test_input "${CURRENT_TEST_BINARY_DIR}/HITAnelasticForcing.i")
    set(test_simulation_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.simulation.log")
    set(test_checker_log "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.checker.log")
    add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
        "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
        "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
        "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
        "-DNRANKS=${NP}"
        "-DTEST_EXE=${TEST_EXE}"
        "-DCONFIG=$<CONFIG>"
        "-DINPUT=${test_input}"
        "-DCOMMON_OPTIONS=${COMMON_OPTIONS}"
        "-DFORCED_OPTIONS=${HIT_TEST_FORCED_OPTIONS}"
        "-DUNFORCED_OPTIONS=${HIT_TEST_UNFORCED_OPTIONS}"
        "-DCHECK_MODE=${HIT_TEST_CHECK_MODE}"
        "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
        "-DSIMULATION_LOG=${test_simulation_log}"
        "-DCHECKER_LOG=${test_checker_log}"
        "-DCHECKER=$<TARGET_FILE:erf_hit_anelastic_forcing_check>"
        "-DPLOTFILE_INIT=${CURRENT_TEST_BINARY_DIR}/plt_forced00000"
        "-DPLOTFILE_FORCED=${CURRENT_TEST_BINARY_DIR}/plt_forced${HIT_TEST_FINAL_STEP}"
        "-DPLOTFILE_UNFORCED=${CURRENT_TEST_BINARY_DIR}/plt_unforced${HIT_TEST_FINAL_STEP}"
        "-DDIV_TOL=${DIV_TOL}"
        -P ${PROJECT_SOURCE_DIR}/Tests/RunHITAnelasticForcing.cmake)
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression;anelastic"
        ATTACHED_FILES_ON_FAIL "${test_simulation_log}.forced;${test_simulation_log}.unforced;${test_checker_log}")
endfunction(add_test_hit_anelastic_forcing)

add_test_hit_anelastic_forcing(AnelasticHIT_CustomForcing
    "${_tp_anelastic_mlmg_tol}" "${_tp_anelastic_poisson}")

add_test_hit_anelastic_forcing(AnelasticHIT_StartupGainCap
    "${_tp_anelastic_mlmg_tol}"
    "${_tp_anelastic_poisson} prob.V_0=0.0 max_step=1 erf.plot_int_1=1"
    FINAL_STEP "00001"
    CHECK_MODE "gain_cap"
    FORCED_OPTIONS "prob.max_force_gain=0.01"
    UNFORCED_OPTIONS "prob.max_force_gain=0.05")

add_test_hit_anelastic_forcing(AnelasticHIT_AMR_NestedPatch
    "${_tp_anelastic_mlmg_tol}"
    "${_tp_anelastic_poisson} amr.max_level=1 amr.ref_ratio=2 amr.blocking_factor=4 amr.subcycling_mode=Auto erf.coupling_type=TwoWay erf.refinement_indicators=patch1 \"erf.patch1.in_box_lo=1.5707963267948966 1.5707963267948966 1.5707963267948966\" \"erf.patch1.in_box_hi=4.7123889803846897 4.7123889803846897 4.7123889803846897\""
    CHECK_MODE "amr")

if(ERF_ENABLE_MPI AND NOT WIN32)
    set(_hit_forcing_dir "${CMAKE_CURRENT_SOURCE_DIR}/test_files/HITAnelasticForcing")
    add_test_abort(AnelasticHIT_RejectLegacyRhothetaHook
        "${_hit_forcing_dir}" HITAnelasticForcing.i
        "erf.add_custom_rhotheta_forcing is not used by hit_anelastic"
        "erf.add_custom_rhotheta_forcing=true")
    add_test_abort(AnelasticHIT_RejectLegacyMoistureHook
        "${_hit_forcing_dir}" HITAnelasticForcing.i
        "erf.add_custom_moisture_forcing is not used by hit_anelastic"
        "erf.add_custom_moisture_forcing=true")
    add_test_abort(AnelasticHIT_RejectSeamAMRPatch
        "${_hit_forcing_dir}" HITAnelasticForcing.i
        "refined patches may not touch or straddle a periodic domain boundary"
        "max_step=1 amr.max_level=1 amr.ref_ratio=2 amr.blocking_factor=4 erf.refinement_indicators=seam 'erf.seam.in_box_lo=1.5707963267948966 1.5707963267948966 0.0' 'erf.seam.in_box_hi=4.7123889803846897 4.7123889803846897 1.5707963267948966'")
endif()

# Tiling and OpenMP threading invariance, bit for bit (ctest -L tiling)
include("${CMAKE_CURRENT_LIST_DIR}/TilingInvariance.cmake")

#=============================================================================
# Performance tests
#=============================================================================
