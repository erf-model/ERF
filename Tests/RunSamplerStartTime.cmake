# Run one deck twice, without (in ref/) and with (in start/) the start times of the line, plane
# and station samplers (erf.line_sampling_start_time, erf.plane_sampling_start_time,
# erf.station_sampling_start_time, given in START_OPTIONS), and hold the run with them to what
# the inputs promise:
#
#   - a sampler writes nothing before its start time: the line and plane plotfiles of the run
#     are those of the steps in LINE_STEPS and PLANE_STEPS and no others, and the station
#     series STATION_FILE has no row before STATION_START_TIME, the row at the initial
#     condition included;
#   - what it writes from then on is what the run without a start time writes at the same
#     steps: each of those plotfiles is identical, and the station rows are the same lines of
#     text;
#   - the start times do not change the answer: PLTFILE is identical.
#
# LINE_STEPS_REF, PLANE_STEPS_REF and STATION_ROWS_REF say what the run without start times
# must write, so that the test cannot pass on a deck in which a sampler is off, or writes
# nothing before its start time. The lists of steps are separated by spaces.
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE PLTFILE RUN_TIMEOUT START_OPTIONS
            LINE_NAME LINE_STEPS_REF LINE_STEPS PLANE_NAME PLANE_STEPS_REF PLANE_STEPS
            STATION_FILE STATION_START_TIME STATION_ROWS_REF STATION_ROWS)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunSamplerStartTime.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunSamplerStartTime.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

# On Windows the executables are named with a wildcard for the config subdirectory
# a multi-config generator picks; execute_process does not expand it.
erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunSamplerStartTime.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunSamplerStartTime.cmake: fcompare")

separate_arguments(common_options UNIX_COMMAND "${COMMON_OPTIONS}")
separate_arguments(start_options  UNIX_COMMAND "${START_OPTIONS}")

set(REF_DIR   "${WORKING_DIRECTORY}/ref")
set(START_DIR "${WORKING_DIRECTORY}/start")
file(REMOVE_RECURSE "${REF_DIR}" "${START_DIR}")
file(MAKE_DIRECTORY "${REF_DIR}" "${START_DIR}")
file(REMOVE "${WORKING_DIRECTORY}/parity.log")

# MPIEXEC may be a multi-word command such as "flux run"; the helper splits
# it, validates the program and applies MPIEXEC_PREFLAGS. An empty MPIEXEC
# yields an empty prefix, so the runs stay serial.
erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunSamplerStartTime.cmake")
erf_mpi_launcher_command(launch_one
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunSamplerStartTime.cmake")

function(run_leg dir)
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${INPUT} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log"
        ERROR_FILE "${dir}/simulation.log"
        TIMEOUT ${RUN_TIMEOUT}
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunSamplerStartTime.cmake: the run in ${dir} failed or exceeded ${RUN_TIMEOUT} s: ${_result}")
    endif()
endfunction()

run_leg("${REF_DIR}"   ${common_options})
run_leg("${START_DIR}" ${common_options} ${start_options})

# The plotfiles <name>_step_NNNNN in dir must be those of the steps in expected, no more and
# no fewer
function(require_sampler_steps dir name expected what)
    file(GLOB _found RELATIVE "${dir}" "${dir}/${name}_step_*")
    set(_steps "")
    foreach(_plotfile IN LISTS _found)
        if(_plotfile MATCHES "_step_0*([0-9]+)$")
            list(APPEND _steps "${CMAKE_MATCH_1}")
        endif()
    endforeach()
    list(SORT _steps COMPARE NATURAL)
    string(JOIN " " _steps ${_steps})
    if(NOT "${_steps}" STREQUAL "${expected}")
        message(FATAL_ERROR "RunSamplerStartTime.cmake: ${what} wrote ${name} at steps '${_steps}', not at '${expected}'")
    endif()
endfunction()

# A plotfile of the run with start times must be the one the run without them wrote
function(require_same_plotfile plotfile what)
    execute_process(
        COMMAND ${launch_one} ${FCOMPARE} --abort_if_not_all_found
                --rel_tol 0 --abs_tol 0
                ${REF_DIR}/${plotfile} ${START_DIR}/${plotfile}
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_VARIABLE _output
        ERROR_VARIABLE _output
        RESULT_VARIABLE _result)
    file(APPEND "${WORKING_DIRECTORY}/parity.log" "==== ${plotfile}\n${_output}\n")
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunSamplerStartTime.cmake: ${plotfile} differs between the two runs, so ${what}: ${_result} (see parity.log)")
    endif()
endfunction()

function(require_same_samples name steps)
    separate_arguments(_steps UNIX_COMMAND "${steps}")
    foreach(_step IN LISTS _steps)
        string(LENGTH "${_step}" _ndigits)
        set(_padded "${_step}")
        if(_ndigits LESS 5)
            math(EXPR _nzeros "5 - ${_ndigits}")
            string(REPEAT "0" ${_nzeros} _zeros)
            set(_padded "${_zeros}${_step}")
        endif()
        require_same_plotfile("${name}_step_${_padded}" "a start time changed a sample written after it")
    endforeach()
endfunction()

require_sampler_steps("${REF_DIR}"   "${LINE_NAME}"  "${LINE_STEPS_REF}"  "the run without start times")
require_sampler_steps("${REF_DIR}"   "${PLANE_NAME}" "${PLANE_STEPS_REF}" "the run without start times")
require_sampler_steps("${START_DIR}" "${LINE_NAME}"  "${LINE_STEPS}"      "the run with start times")
require_sampler_steps("${START_DIR}" "${PLANE_NAME}" "${PLANE_STEPS}"     "the run with start times")
require_same_samples("${LINE_NAME}"  "${LINE_STEPS}")
require_same_samples("${PLANE_NAME}" "${PLANE_STEPS}")

# The station series: the data rows of a file, the comment lines of its header left out
function(station_rows file out_var)
    if(NOT EXISTS "${file}")
        message(FATAL_ERROR "RunSamplerStartTime.cmake: no station series ${file}")
    endif()
    file(STRINGS "${file}" _lines)
    set(_rows "")
    foreach(_line IN LISTS _lines)
        if(NOT _line MATCHES "^#")
            list(APPEND _rows "${_line}")
        endif()
    endforeach()
    set(${out_var} "${_rows}" PARENT_SCOPE)
endfunction()

station_rows("${REF_DIR}/${STATION_FILE}"   ref_rows)
station_rows("${START_DIR}/${STATION_FILE}" start_rows)

# The rows of the run without a start time at or after it; the time is the first column
set(expected_rows "")
foreach(_row IN LISTS ref_rows)
    if(NOT _row MATCHES "^[ \t]*([^ \t]+)")
        message(FATAL_ERROR "RunSamplerStartTime.cmake: cannot read the time of the row '${_row}' of ${STATION_FILE}")
    endif()
    if(NOT CMAKE_MATCH_1 LESS STATION_START_TIME)
        list(APPEND expected_rows "${_row}")
    endif()
endforeach()

list(LENGTH ref_rows n_ref)
list(LENGTH start_rows n_start)
if(NOT n_ref EQUAL STATION_ROWS_REF)
    message(FATAL_ERROR "RunSamplerStartTime.cmake: the run without start times wrote ${n_ref} rows of ${STATION_FILE}, not ${STATION_ROWS_REF}")
endif()
if(NOT n_start EQUAL STATION_ROWS)
    message(FATAL_ERROR "RunSamplerStartTime.cmake: the run with start times wrote ${n_start} rows of ${STATION_FILE}, not ${STATION_ROWS}")
endif()
if(NOT "${start_rows}" STREQUAL "${expected_rows}")
    message(FATAL_ERROR "RunSamplerStartTime.cmake: the rows of ${STATION_FILE} written with a start time of ${STATION_START_TIME} "
                        "are not the rows from that time on of the run without it")
endif()

foreach(dir "${REF_DIR}" "${START_DIR}")
    if(NOT EXISTS "${dir}/${PLTFILE}/Header")
        message(FATAL_ERROR "RunSamplerStartTime.cmake: no ${PLTFILE} in ${dir}")
    endif()
endforeach()
require_same_plotfile("${PLTFILE}" "the start times changed the answer")

message(STATUS "RunSamplerStartTime: ${LINE_NAME} at steps '${LINE_STEPS}', ${PLANE_NAME} at steps '${PLANE_STEPS}' and "
               "${n_start} of ${n_ref} rows of ${STATION_FILE}, each as written without a start time; ${PLTFILE} is unchanged")
