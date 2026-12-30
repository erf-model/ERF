# Run Tests/test_files/TwoStream_NoahMPLevels four ways and check each with
# check_two_stream_noahmp_levels.py: two-stream radiation feeding Noah-MP on two levels.
#
#   own     level 1 runs Noah-MP on its own nested land file and sweeps its own columns;
#   nested  the same land, with a level that stops below the domain top and so takes its
#           radiation (Noah-MP's forcing included) from level 0;
#   interp  no level-1 land file: level 1 takes its land state from level 0;
#   regrid  the refined region moves, which a level running Noah-MP on its own land file
#           cannot do: the run must stop with the message that says so.
#
# With ONLY_HOST_THREADS (test NoahMP_HostThreads) it runs none of these, but the own leg's
# deck on one rank with several blocks and a land step every ERF step, on 1 and on 4 host
# threads (erf.noahmp_host_threads): the plotfiles must be identical.
#
# The level-0 land file, the sounding and Noah-MP's table are those of
# Exec/RegTests/NoahMP_Ideal (LAND_DIR).
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY LAND_DIR FEXTRACT PYTHON_EXE CHECKER)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamNoahMPLevels.cmake: ERF executable")
erf_resolve_executable(FEXTRACT "${FEXTRACT}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamNoahMPLevels.cmake: fextract")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamNoahMPLevels.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)
get_filename_component(input_name "${INPUT}" NAME)

# Stage a leg's run directory; the driver reads every file by a relative name.
function(stage_leg dir)
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}")
    file(COPY "${INPUT}" "${input_dir}/namelist.erf" "${input_dir}/wrfinput_d02"
              "${LAND_DIR}/wrfinput_d01" "${LAND_DIR}/input_sounding"
              "${LAND_DIR}/NoahmpTable.TBL"
         DESTINATION "${dir}")
endfunction()

function(run_leg leg expect_success)
    set(dir "${WORKING_DIRECTORY}/${leg}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${input_name} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log"
        ERROR_FILE "${dir}/simulation.log"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(expect_success AND NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: the ${leg} run failed: ${_result} (see ${dir}/simulation.log)")
    endif()
    set(run_result "${_result}" PARENT_SCOPE)
endfunction()

function(check_leg leg)
    set(dir "${WORKING_DIRECTORY}/${leg}")
    execute_process(
        COMMAND "${PYTHON_EXE}" "${CHECKER}" --leg ${leg} --run-dir "${dir}"
                --fextract "${FEXTRACT}"
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/checker.log"
        ERROR_FILE "${dir}/checker.log"
        RESULT_VARIABLE check_result)
    file(READ "${dir}/checker.log" check_output)
    message("${check_output}")
    if(NOT check_result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: the checker failed on the ${leg} run: ${check_result}")
    endif()
endfunction()

if(ONLY_HOST_THREADS)
    if("${FCOMPARE}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: FCOMPARE must be given with ONLY_HOST_THREADS")
    endif()
    erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
        CONTEXT "RunTwoStreamNoahMPLevels.cmake: fcompare")
    foreach(nthreads 1 4)
        set(leg threads_${nthreads})
        stage_leg("${WORKING_DIRECTORY}/${leg}")
        # The first land step always runs on one thread, so take one every ERF step
        file(READ "${WORKING_DIRECTORY}/${leg}/namelist.erf" namelist_text)
        string(REGEX REPLACE "(FORCING|NOAH|OUTPUT)_TIMESTEP( *)= 3600" "\\1_TIMESTEP\\2= 1" namelist_1s "${namelist_text}")
        if(namelist_1s STREQUAL namelist_text)
            message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: no *_TIMESTEP = 3600 to replace in ${WORKING_DIRECTORY}/${leg}/namelist.erf")
        endif()
        file(WRITE "${WORKING_DIRECTORY}/${leg}/namelist.erf" "${namelist_1s}")
        run_leg(${leg} TRUE erf.noahmp_host_threads=${nthreads} amr.max_grid_size=2 max_step=12
                erf.plot2d_int_1=12 erf.plot_int_1=12 "erf.plot_vars_1=density theta x_velocity")
    endforeach()
    file(READ "${WORKING_DIRECTORY}/threads_4/simulation.log" threads_log)
    if(NOT threads_log MATCHES "\\(4 blocks on 4 host threads\\)")
        message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: the threads_4 run did not run 4 blocks on 4 host threads (see ${WORKING_DIRECTORY}/threads_4/simulation.log)")
    endif()
    foreach(plt plt00012 plt2d00012)
        execute_process(
            COMMAND "${FCOMPARE}" "${WORKING_DIRECTORY}/threads_1/${plt}" "${WORKING_DIRECTORY}/threads_4/${plt}"
            OUTPUT_VARIABLE fc_out
            ERROR_VARIABLE fc_out
            RESULT_VARIABLE fc_rc)
        if(NOT fc_rc EQUAL 0)
            message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: ${plt} depends on erf.noahmp_host_threads (${fc_rc}):\n${fc_out}")
        endif()
    endforeach()
    message("1 and 4 host threads give the same plotfiles")
    return()
endif()

if(NOT ONLY_RESTART_PARITY)
    stage_leg("${WORKING_DIRECTORY}/own")
    run_leg(own TRUE)
    check_leg(own)

    # A level that stops at z = 300 m: no amr.refine_whole_domain_dir, and a 3D box.
    stage_leg("${WORKING_DIRECTORY}/nested")
    run_leg(nested TRUE
            amr.refine_whole_domain_dir=-1
            "erf.patch.in_box_lo=250.0 250.0 0.0" "erf.patch.in_box_hi=750.0 750.0 300.0")
    check_leg(nested)

    stage_leg("${WORKING_DIRECTORY}/interp")
    file(STRINGS "${WORKING_DIRECTORY}/interp/namelist.erf" namelist_lines)
    list(FILTER namelist_lines EXCLUDE REGEX "ERF_SETUP_FILE_02")
    list(JOIN namelist_lines "\n" namelist_text)
    file(WRITE "${WORKING_DIRECTORY}/interp/namelist.erf" "${namelist_text}\n")
    run_leg(interp TRUE)
    check_leg(interp)

    # The region moves at t = 0.5 s, so the regrid before step 2 rebuilds level 1.
    stage_leg("${WORKING_DIRECTORY}/regrid")
    run_leg(regrid FALSE
            "erf.refinement_indicators=patch moved" erf.patch.end_time=0.5
            erf.moved.max_level=1 "erf.moved.in_box_lo=0.0 0.0" "erf.moved.in_box_hi=500.0 500.0"
            erf.moved.start_time=0.5 erf.regrid_int=1)
    file(READ "${WORKING_DIRECTORY}/regrid/simulation.log" regrid_log)
    set(expected "Regridding level 1 would rebuild its Noah-MP land state")
    if(run_result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: the regrid run completed; it must stop when level 1, which runs Noah-MP on its own land file, is rebuilt")
    endif()
    string(FIND "${regrid_log}" "${expected}" found)
    if(found EQUAL -1)
        message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: the regrid run stopped (${run_result}) without the message '${expected}' (see ${WORKING_DIRECTORY}/regrid/simulation.log)")
    endif()
    message("regrid: stopped with '${expected}'")
endif()

# Restart parity for both full-size level-1 patch (4x4 active == 4x4 setup file) and
# cropped level-1 patch (2x4 active inside 4x4 setup file): compare uninterrupted step-4
# land state against step-2-checkpoint restart to step 4.
stage_leg("${WORKING_DIRECTORY}/full_cold")
run_leg(full_cold TRUE max_step=4 erf.check_file=chk erf.check_int=2 erf.plot2d_int_1=4)
stage_leg("${WORKING_DIRECTORY}/full_restart")
file(COPY "${WORKING_DIRECTORY}/full_cold/chk00002" DESTINATION "${WORKING_DIRECTORY}/full_restart")
run_leg(full_restart TRUE max_step=4 erf.restart=chk00002 erf.check_file=chk erf.check_int=2 erf.plot2d_int_1=4)
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --leg restart_parity
            --run-dir "${WORKING_DIRECTORY}/full_restart"
            --cold-dir "${WORKING_DIRECTORY}/full_cold"
            --fextract "${FEXTRACT}"
            --plotfile plt2d00004
            --expected-l1-footprint 2 2 5 5
            --expected-l1-payload 4 4
    WORKING_DIRECTORY "${WORKING_DIRECTORY}/full_restart"
    OUTPUT_FILE "${WORKING_DIRECTORY}/full_restart/checker.log"
    ERROR_FILE "${WORKING_DIRECTORY}/full_restart/checker.log"
    RESULT_VARIABLE full_rst_rc)
file(READ "${WORKING_DIRECTORY}/full_restart/checker.log" full_rst_out)
message("${full_rst_out}")
if(NOT full_rst_rc EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: full_restart parity check failed (${full_rst_rc})")
endif()

stage_leg("${WORKING_DIRECTORY}/cropped_cold")
run_leg(cropped_cold TRUE max_step=4 "erf.patch.in_box_hi=500.0 750.0"
        erf.check_file=chk erf.check_int=2 erf.plot2d_int_1=4)
stage_leg("${WORKING_DIRECTORY}/cropped_restart")
file(COPY "${WORKING_DIRECTORY}/cropped_cold/chk00002" DESTINATION "${WORKING_DIRECTORY}/cropped_restart")
run_leg(cropped_restart TRUE max_step=4 "erf.patch.in_box_hi=500.0 750.0"
        erf.restart=chk00002 erf.check_file=chk erf.check_int=2 erf.plot2d_int_1=4)
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --leg restart_parity
            --run-dir "${WORKING_DIRECTORY}/cropped_restart"
            --cold-dir "${WORKING_DIRECTORY}/cropped_cold"
            --fextract "${FEXTRACT}"
            --plotfile plt2d00004
            --expected-l1-footprint 2 2 3 5
            --expected-l1-payload 4 4
    WORKING_DIRECTORY "${WORKING_DIRECTORY}/cropped_restart"
    OUTPUT_FILE "${WORKING_DIRECTORY}/cropped_restart/checker.log"
    ERROR_FILE "${WORKING_DIRECTORY}/cropped_restart/checker.log"
    RESULT_VARIABLE crop_rst_rc)
file(READ "${WORKING_DIRECTORY}/cropped_restart/checker.log" crop_rst_out)
message("${crop_rst_out}")
if(NOT crop_rst_rc EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamNoahMPLevels.cmake: cropped_restart parity check failed (${crop_rst_rc})")
endif()
