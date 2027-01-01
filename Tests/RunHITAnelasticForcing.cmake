include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY SIMULATION_LOG CHECKER_LOG CHECKER
            PLOTFILE_INIT PLOTFILE_FORCED PLOTFILE_UNFORCED DIV_TOL)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunHITAnelasticForcing.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunHITAnelasticForcing.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunHITAnelasticForcing.cmake: ERF executable")
erf_resolve_executable(CHECKER "${CHECKER}" CONFIG "${CONFIG}"
    CONTEXT "RunHITAnelasticForcing.cmake: checker")

erf_mpi_launcher_command(mpi_launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunHITAnelasticForcing.cmake")
erf_mpi_launcher_command(mpi_launch_one
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunHITAnelasticForcing.cmake")

file(REMOVE_RECURSE "${PLOTFILE_INIT}" "${PLOTFILE_FORCED}" "${PLOTFILE_UNFORCED}")

separate_arguments(common_options UNIX_COMMAND "${COMMON_OPTIONS}")
separate_arguments(forced_options UNIX_COMMAND "${FORCED_OPTIONS}")
separate_arguments(unforced_options UNIX_COMMAND "${UNFORCED_OPTIONS}")

execute_process(
    COMMAND ${mpi_launch} ${TEST_EXE} ${INPUT} ${common_options} ${forced_options}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${SIMULATION_LOG}.forced"
    ERROR_FILE "${SIMULATION_LOG}.forced"
    RESULT_VARIABLE forced_result)
if(NOT forced_result EQUAL 0)
    message(FATAL_ERROR "forced HIT anelastic simulation failed: ${forced_result} (see ${SIMULATION_LOG}.forced)")
endif()

if("${CHECK_MODE}" STREQUAL "gain_cap")
    set(_leg2_cmd ${mpi_launch} ${TEST_EXE} ${INPUT} ${common_options}
                  erf.plot_file_1=plt_unforced ${unforced_options})
else()
    set(_leg2_cmd ${mpi_launch} ${TEST_EXE} ${INPUT} ${common_options} ${unforced_options}
                  erf.plot_file_1=plt_unforced
                  erf.add_custom_momentum_forcing=false
                  erf.add_custom_scalar_forcing=false)
endif()

execute_process(
    COMMAND ${_leg2_cmd}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${SIMULATION_LOG}.unforced"
    ERROR_FILE "${SIMULATION_LOG}.unforced"
    RESULT_VARIABLE unforced_result)
if(NOT unforced_result EQUAL 0)
    message(FATAL_ERROR "unforced HIT anelastic control failed: ${unforced_result} (see ${SIMULATION_LOG}.unforced)")
endif()

set(_checker_args ${PLOTFILE_INIT} ${PLOTFILE_FORCED} ${PLOTFILE_UNFORCED} ${DIV_TOL})
if(NOT "${CHECK_MODE}" STREQUAL "")
    list(APPEND _checker_args "${CHECK_MODE}")
endif()

execute_process(
    COMMAND ${mpi_launch_one} ${CHECKER} ${_checker_args}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${CHECKER_LOG}"
    ERROR_FILE "${CHECKER_LOG}"
    RESULT_VARIABLE checker_result)
if(NOT checker_result EQUAL 0)
    file(READ "${CHECKER_LOG}" checker_output)
    message(FATAL_ERROR "HIT anelastic forcing check failed (${checker_result}):\n${checker_output}")
endif()
