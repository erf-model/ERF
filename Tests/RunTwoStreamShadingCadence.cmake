# Compare the TwoStream terrain/building shadow cache with searches on every
# sweep.  The checked fixture is deliberately short for CI; callers can pass
# RUN_OPTIONS="max_step=<N>" to measure a longer moving-sun interval.
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE HEIGHT_FILE SOUNDING)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamShadingCadence.cmake: ${arg} is required")
    endif()
endforeach()
if(NOT DEFINED RUN_OPTIONS)
    set(RUN_OPTIONS "")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamShadingCadence.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamShadingCadence.cmake: fcompare")
erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS} PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamShadingCadence.cmake")
erf_mpi_launcher_command(launch_one
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1 PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamShadingCadence.cmake")
separate_arguments(run_options NATIVE_COMMAND "${RUN_OPTIONS}")

function(run_cadence label interval out_dir out_elapsed)
    set(dir "${WORKING_DIRECTORY}/${label}")
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}")
    file(COPY "${SOUNDING}" DESTINATION "${dir}")
    configure_file("${HEIGHT_FILE}" "${dir}/building_heights.txt" COPYONLY)
    string(TIMESTAMP started "%s" UTC)
    execute_process(COMMAND ${launch} ${TEST_EXE} ${INPUT}
        erf.shading_update_interval=${interval} ${run_options}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log" ERROR_FILE "${dir}/simulation.log"
        TIMEOUT 600 RESULT_VARIABLE result)
    string(TIMESTAMP finished "%s" UTC)
    math(EXPR elapsed "${finished} - ${started}")
    if(NOT result EQUAL 0)
        message(FATAL_ERROR "TwoStream ${label} shading run failed (${result}); see ${dir}/simulation.log")
    endif()
    set(${out_dir} "${dir}" PARENT_SCOPE)
    set(${out_elapsed} "${elapsed}" PARENT_SCOPE)
endfunction()

run_cadence(every_sweep 0 every_dir every_seconds)
# The deck spans two seconds, so this run exercises a scheduled refresh at one
# second rather than only the initial cache fill.
run_cadence(one_second 1 one_dir one_seconds)
message(STATUS "TwoStream shading cadence wall times: every sweep=${every_seconds}s; 1 s=${one_seconds}s")

# Over this short, moving-sun CI fixture the shadow geometry does not cross a
# cell boundary.  Both schedules must therefore produce bitwise-identical
# diagnostics and SLM forcing; a longer manual invocation reports the timing
# tradeoff over an application-sized interval.
foreach(name building00004 plt_lsm_00004)
    foreach(dir "${every_dir}" "${one_dir}")
        if(NOT EXISTS "${dir}/${name}/Header")
            message(FATAL_ERROR "Missing ${name} from ${dir}")
        endif()
    endforeach()
    execute_process(COMMAND ${launch_one} ${FCOMPARE}
        --abort_if_not_all_found --rel_tol 0 --abs_tol 0
        "${every_dir}/${name}" "${one_dir}/${name}"
        OUTPUT_FILE "${WORKING_DIRECTORY}/${name}.cadence.log"
        ERROR_FILE "${WORKING_DIRECTORY}/${name}.cadence.log"
        RESULT_VARIABLE compare_result)
    if(NOT compare_result EQUAL 0)
        message(FATAL_ERROR "TwoStream shading cadence differs for ${name}; see ${name}.cadence.log")
    endif()
endforeach()
