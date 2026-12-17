include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY SIMULATION_LOG CHECKER_LOG CHECKER
            PLOTFILE_A PLOTFILE_B SHIFT_X SHIFT_Y SHIFT_Z TOL)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTriplyPeriodicAnelastic.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTriplyPeriodicAnelastic.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTriplyPeriodicAnelastic.cmake: ERF executable")
erf_resolve_executable(CHECKER "${CHECKER}" CONFIG "${CONFIG}"
    CONTEXT "RunTriplyPeriodicAnelastic.cmake: checker")

erf_mpi_launcher_command(mpi_launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTriplyPeriodicAnelastic.cmake")
erf_mpi_launcher_command(mpi_launch_one
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTriplyPeriodicAnelastic.cmake")

file(REMOVE_RECURSE "${PLOTFILE_A}" "${PLOTFILE_B}")

separate_arguments(common_options UNIX_COMMAND "${COMMON_OPTIONS}")
separate_arguments(options_a UNIX_COMMAND "${OPTIONS_A}")
separate_arguments(options_b UNIX_COMMAND "${OPTIONS_B}")

execute_process(
    COMMAND ${mpi_launch} ${TEST_EXE} ${INPUT} ${common_options} ${options_a}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${SIMULATION_LOG}.a"
    ERROR_FILE "${SIMULATION_LOG}.a"
    RESULT_VARIABLE result_a)
if(NOT result_a EQUAL 0)
    message(FATAL_ERROR "triply periodic anelastic run A failed: ${result_a} (see ${SIMULATION_LOG}.a)")
endif()

execute_process(
    COMMAND ${mpi_launch} ${TEST_EXE} ${INPUT} ${common_options} ${options_b}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${SIMULATION_LOG}.b"
    ERROR_FILE "${SIMULATION_LOG}.b"
    RESULT_VARIABLE result_b)
if(NOT result_b EQUAL 0)
    message(FATAL_ERROR "triply periodic anelastic run B failed: ${result_b} (see ${SIMULATION_LOG}.b)")
endif()

execute_process(
    COMMAND ${mpi_launch_one}
            ${CHECKER} ${PLOTFILE_A} ${PLOTFILE_B} ${SHIFT_X} ${SHIFT_Y} ${SHIFT_Z} ${TOL} ${CHECK_MODE}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${CHECKER_LOG}"
    ERROR_FILE "${CHECKER_LOG}"
    RESULT_VARIABLE checker_result)
if(NOT checker_result EQUAL 0)
    file(READ "${CHECKER_LOG}" checker_output)
    message(FATAL_ERROR "triply periodic anelastic check failed (${checker_result}):\n${checker_output}")
endif()
