# Run the TwoStream_SEBSoilHeatCapacity deck (erf.radiation.seb_heat_capacity_from_soil_water)
# and the WRFInput_SEBTypeMaps deck in the legs below, and check them with
# check_two_stream_seb_soil_heat_capacity.py (see Tests/test_files/TwoStream_SEBSoilHeatCapacity/README.md):
#   water      the deck as it is: each column's capacity from its draining deep water;
#   fixed      the input off: the one capacity of the soil at seb_q_sfc_default, as before;
#   restart    the water leg checkpointed half-way and restarted: its last 2D plotfile
#              equals the water leg's;
#   two_level  the water leg with a level 1 made half-way over the middle half of x
#              (regridded every step, no subcycling): level 1 checked as level 0;
#   map        the WRFInput_SEBTypeMaps deck with erf.radiation.seb_soil_type_from_file and
#              the input: each land column takes its own ISLTYP's porosity and quartz. Run
#              only with MAP_DIR (a build with NetCDF and Python's netCDF4).
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE PYTHON_EXE CHECKER STEPS)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBSoilHeatCapacity.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBSoilHeatCapacity.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSoilHeatCapacity.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSoilHeatCapacity.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBSoilHeatCapacity.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)
set(flag erf.radiation.seb_heat_capacity_from_soil_water)
set(vars "seb_t_sfc seb_t_deep seb_q_sfc seb_q_deep seb_ground_heat_flux seb_surface_heat_capacity")

# Run DECK in WORKING_DIRECTORY/<name>, writing <log>; FRESH empties the directory first.
# Extra inputs after steps.
function(run_in name log fresh deck steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    if(fresh)
        file(REMOVE_RECURSE "${dir}")
        file(MAKE_DIRECTORY "${dir}")
    endif()
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${deck} max_step=${steps} "erf.plot2d_vars_1=${vars}" ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSoilHeatCapacity.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

function(check mode)
    execute_process(
        COMMAND "${PYTHON_EXE}" "${CHECKER}" ${mode} ${ARGN}
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_VARIABLE _out
        ERROR_VARIABLE _out
        RESULT_VARIABLE _result)
    message("${_out}")
    file(APPEND "${WORKING_DIRECTORY}/checker.log" "${mode} ${ARGN}\n${_out}\n")
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSoilHeatCapacity.cmake: the ${mode} check failed")
    endif()
endfunction()

file(REMOVE "${WORKING_DIRECTORY}/checker.log")

# The deck reads input_sounding from where it runs.
foreach(leg water fixed restart two_level)
    file(REMOVE_RECURSE "${WORKING_DIRECTORY}/${leg}")
    file(MAKE_DIRECTORY "${WORKING_DIRECTORY}/${leg}")
    file(COPY "${input_dir}/input_sounding" DESTINATION "${WORKING_DIRECTORY}/${leg}")
endforeach()

run_in(water simulation.log FALSE ${INPUT} ${STEPS})
check(water --dir "${WORKING_DIRECTORY}/water" --steps ${STEPS})

run_in(fixed simulation.log FALSE ${INPUT} 3 ${flag}=false)
check(fixed --dir "${WORKING_DIRECTORY}/fixed" --steps 3)

# Checkpointed half-way, then restarted from that checkpoint.
math(EXPR chk_step "${STEPS} / 2")
set(chkfile "chk")
string(LENGTH "${chk_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
run_in(restart checkpoint.log FALSE ${INPUT} ${chk_step} erf.check_int=${chk_step})
run_in(restart restart.log FALSE ${INPUT} ${STEPS} erf.restart=chk${_zeros}${chk_step})
string(LENGTH "${STEPS}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(last2d "plt2d${_zeros}${STEPS}")
execute_process(
    COMMAND ${FCOMPARE} --abort_if_not_all_found
            "${WORKING_DIRECTORY}/water/${last2d}" "${WORKING_DIRECTORY}/restart/${last2d}"
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    ERROR_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    RESULT_VARIABLE fcompare_result)
if(NOT fcompare_result EQUAL 0)
    file(READ "${WORKING_DIRECTORY}/restart/fcompare.log" fcompare_output)
    message(FATAL_ERROR "RunTwoStreamSEBSoilHeatCapacity.cmake: the restarted ${last2d} differs "
                        "from the straight run's:\n${fcompare_output}")
endif()

# Level 1 over the middle half of x, the whole depth (the balance needs whole columns),
# made half-way through and regridded every step, without subcycling.
math(EXPR level_start "${STEPS} / 2")
run_in(two_level simulation.log FALSE ${INPUT} ${STEPS}
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${level_start}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)
check(water --dir "${WORKING_DIRECTORY}/two_level" --steps ${STEPS} --levels 2)

if("${MAP_DIR}" STREQUAL "")
    message("RunTwoStreamSEBSoilHeatCapacity.cmake: no MAP_DIR, so the map leg is not run")
    return()
endif()

# The soil categories of a wrfinput file. The WRFInput_SEBTypeMaps deck holds the soil
# water at 0.18; the deep reservoir needs no other input with a soil category. The deep soil
# starts 1 K above the skin (300 K), so the heat conducted in step 1 gives back C_s.
set(map "${WORKING_DIRECTORY}/map")
file(REMOVE_RECURSE "${map}")
file(MAKE_DIRECTORY "${map}")
execute_process(
    COMMAND "${PYTHON_EXE}" "${MAP_DIR}/make_wrfinput.py"
    WORKING_DIRECTORY "${map}"
    OUTPUT_FILE "${map}/make_wrfinput.log"
    ERROR_FILE "${map}/make_wrfinput.log"
    RESULT_VARIABLE _result)
if(NOT _result EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamSEBSoilHeatCapacity.cmake: make_wrfinput.py failed (see ${map}/make_wrfinput.log)")
endif()
run_in(map simulation.log FALSE "${MAP_DIR}/WRFInput_SEBTypeMaps.i" 1
       ${flag}=true erf.radiation.seb_deep_prognostic_enable=true
       erf.radiation.seb_t_deep_default=301.0)
check(map --dir "${map}" --wrfinput "${map}/wrfinput_d01")
