# Run the TwoStream_SEBLeafAreaDate deck (erf.radiation.seb_leaf_area_index_follows_date) in
# the legs below and check them with check_two_stream_seb_leaf_area_date.py (see
# Tests/test_files/TwoStream_SEBLeafAreaDate/README.md):
#   date       the deck as it is: the leaf area index of every plotfile is the table value
#              at the model date;
#   south      the date leg at rad_cons_lat = -30: the months move by half a year;
#   two_level  the date leg with a level 1 made half-way (regridded every step, no
#              subcycling): level 1 checked as level 0;
#   jump       the date leg's checkpoint at step STEPS/2 restarted with start_datetime two
#              months later, for one step: the step takes the leaf area index of the new
#              date (checked as in date, from the plotfile written at the restart) ...
#   fixed      ... and is, bit for bit, the step restarted without the input and with
#              erf.radiation.seb_leaf_area_index set to that value ...
#   stay       ... and differs from the step restarted with the old start_datetime;
#   restart    the date leg checkpointed half-way and restarted: its last 2D plotfile
#              equals the date leg's;
#   under      the date leg with soil under the canopy, whose stem area index follows the date
#              too, and
#   under_restart   the same restarted half-way: equal last 2D plotfiles.
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE PYTHON_EXE CHECKER STEPS)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBLeafAreaDate.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBLeafAreaDate.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBLeafAreaDate.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBLeafAreaDate.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBLeafAreaDate.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)
set(start "2026-04-01 00:00:00")
set(later "2026-06-01 00:00:00")

function(run_in name log steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${INPUT} max_step=${steps} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBLeafAreaDate.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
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
        message(FATAL_ERROR "RunTwoStreamSEBLeafAreaDate.cmake: the ${mode} check failed")
    endif()
endfunction()

# plt2d/chk names: five digits
function(padded out n)
    string(LENGTH "${n}" _len)
    math(EXPR _pad "5 - ${_len}")
    string(REPEAT "0" ${_pad} _zeros)
    set(${out} "${_zeros}${n}" PARENT_SCOPE)
endfunction()

file(REMOVE "${WORKING_DIRECTORY}/checker.log")
foreach(leg date south two_level jump fixed stay restart under under_restart)
    file(REMOVE_RECURSE "${WORKING_DIRECTORY}/${leg}")
    file(MAKE_DIRECTORY "${WORKING_DIRECTORY}/${leg}")
    file(COPY "${input_dir}/input_sounding" DESTINATION "${WORKING_DIRECTORY}/${leg}")
endforeach()

math(EXPR half "${STEPS} / 2")
math(EXPR half1 "${half} + 1")
padded(half_p ${half})
padded(steps_p ${STEPS})
padded(half1_p ${half1})

run_in(date simulation.log ${STEPS} erf.check_int=${half})
check(date --dir "${WORKING_DIRECTORY}/date" --steps ${STEPS} --start "${start}")

run_in(south simulation.log ${STEPS} erf.rad_cons_lat=-30.0)
check(date --dir "${WORKING_DIRECTORY}/south" --steps ${STEPS} --start "${start}" --lat -30.0)

run_in(two_level simulation.log ${STEPS}
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${half}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)
check(date --dir "${WORKING_DIRECTORY}/two_level" --steps ${STEPS} --levels 2 --start "${start}")

# One step from the date leg's checkpoint, two months later.
set(chk "${WORKING_DIRECTORY}/date/chk${half_p}")
run_in(jump simulation.log ${half1} erf.restart=${chk} "start_datetime=\"${later}\"")
check(date --dir "${WORKING_DIRECTORY}/jump" --first ${half} --steps ${half1} --start "${later}")
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" lai --start "${later}" --steps ${half}
    OUTPUT_VARIABLE lai_half OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE _result)
if(NOT _result EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamSEBLeafAreaDate.cmake: the checker could not give the table value")
endif()
run_in(fixed simulation.log ${half1} erf.restart=${chk} "start_datetime=\"${later}\""
       erf.radiation.seb_leaf_area_index_follows_date=false
       erf.radiation.seb_leaf_area_index=${lai_half})
check(same --dir "${WORKING_DIRECTORY}/jump" --other "${WORKING_DIRECTORY}/fixed" --steps ${half1})
run_in(stay simulation.log ${half1} erf.restart=${chk})
check(differ --dir "${WORKING_DIRECTORY}/jump" --other "${WORKING_DIRECTORY}/stay" --steps ${half1})

# The last 2D plotfile of a restarted leg equals the straight one's.
function(same_plotfile straight restarted)
    execute_process(
        COMMAND ${FCOMPARE} --abort_if_not_all_found
                "${WORKING_DIRECTORY}/${straight}/plt2d${steps_p}"
                "${WORKING_DIRECTORY}/${restarted}/plt2d${steps_p}"
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${WORKING_DIRECTORY}/${restarted}/fcompare.log"
        ERROR_FILE "${WORKING_DIRECTORY}/${restarted}/fcompare.log"
        RESULT_VARIABLE fcompare_result)
    if(NOT fcompare_result EQUAL 0)
        file(READ "${WORKING_DIRECTORY}/${restarted}/fcompare.log" fcompare_output)
        message(FATAL_ERROR "RunTwoStreamSEBLeafAreaDate.cmake: the plt2d${steps_p} of ${restarted} "
                            "differs from ${straight}'s:\n${fcompare_output}")
    endif()
endfunction()

run_in(restart restart.log ${STEPS} erf.restart=${chk})
same_plotfile(date restart)

set(under erf.radiation.seb_soil_under_canopy=true
    "erf.plot2d_vars_1=seb_leaf_area_index seb_canopy_resistance seb_lh seb_t_sfc seb_q_sfc q_surf seb_ground_evaporation_share")
run_in(under simulation.log ${STEPS} ${under} erf.check_int=${half})
run_in(under_restart restart.log ${STEPS} ${under} erf.restart=${WORKING_DIRECTORY}/under/chk${half_p})
same_plotfile(under under_restart)
