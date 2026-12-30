# erf.advance_atmosphere = false holds the state of the atmosphere. Five checks on one deck:
#   1. held run: STEPS steps of FIXED_DT; the plotfile at the last step must equal the one at
#      step 0 exactly (fcompare with zero tolerances),
#   2. the held run's log must end the last step at TIME = STEPS * FIXED_DT with DT = FIXED_DT
#      (EXPECTED_END): FIXED_DT is far above the deck's CFL limit, so this also shows that the
#      fixed dt was not lowered,
#   3. control: the same deck with the atmosphere advancing must change the state (fcompare
#      must report a difference), so check 1 cannot pass on a deck that never changes,
#   4. restart: the control run writes a checkpoint at its last step; a held run restarted
#      from it for STEPS more steps must end with the control's last plotfile exactly. This is
#      the use the option is for: advance the atmosphere, then hold it. The control is given
#      the same erf.fixed_dt, which its CFL limit lowers and its checkpoint records; the held
#      restart must step with erf.fixed_dt as given, not with the lowered value,
#   5. back: the held run writes a checkpoint at its last step; a run restarted from it with
#      the atmosphere advancing and the same erf.fixed_dt must lower it to its CFL limit, as a
#      run from the start does. The held run did not check the step, and its checkpoint must
#      not say it did.
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE STEPS FIXED_DT EXPECTED_END)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunHeldAtmosphere.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunHeldAtmosphere.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunHeldAtmosphere.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunHeldAtmosphere.cmake")
erf_mpi_launcher_command(launch_one
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunHeldAtmosphere.cmake")

# plotfile names carry the step padded to five digits
set(_s "0000${STEPS}")
string(LENGTH "${_s}" _len)
math(EXPR _start "${_len} - 5")
string(SUBSTRING "${_s}" ${_start} 5 _s)
set(PLTFILE "plt${_s}")
set(CHKFILE "chk${_s}")
math(EXPR _twice "2 * ${STEPS}")
set(_s "0000${_twice}")
string(LENGTH "${_s}" _len)
math(EXPR _start "${_len} - 5")
string(SUBSTRING "${_s}" ${_start} 5 _s)
set(RESTART_PLTFILE "plt${_s}")

set(HELD_DIR    "${WORKING_DIRECTORY}/held")
set(CONTROL_DIR "${WORKING_DIRECTORY}/control")
set(RESTART_DIR "${WORKING_DIRECTORY}/restart")
file(REMOVE_RECURSE "${HELD_DIR}" "${CONTROL_DIR}" "${RESTART_DIR}")
file(MAKE_DIRECTORY "${HELD_DIR}" "${CONTROL_DIR}" "${RESTART_DIR}")

# auxiliary inputs the deck names relatively (directories are earlier outputs, not inputs)
file(GLOB _aux "${WORKING_DIRECTORY}/*")
foreach(_f IN LISTS _aux)
    if(NOT IS_DIRECTORY "${_f}")
        file(COPY "${_f}" DESTINATION "${HELD_DIR}")
        file(COPY "${_f}" DESTINATION "${CONTROL_DIR}")
        file(COPY "${_f}" DESTINATION "${RESTART_DIR}")
    endif()
endforeach()

function(run_erf dir first_plt last_plt)
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${INPUT} "erf.plot_int_1=${STEPS}" ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log"
        ERROR_FILE "${dir}/simulation.log"
        TIMEOUT 150
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunHeldAtmosphere.cmake: the run in ${dir} failed or timed out: ${_result}")
    endif()
    foreach(_plt ${first_plt} ${last_plt})
        if(NOT EXISTS "${dir}/${_plt}/Header")
            message(FATAL_ERROR "RunHeldAtmosphere.cmake: the run in ${dir} wrote no ${_plt}")
        endif()
    endforeach()
endfunction()

# a log as text with "\n" line ends, whatever the platform wrote
function(read_log file out_var)
    file(READ "${file}" _text)
    string(REPLACE "\r\n" "\n" _text "${_text}")
    set(${out_var} "${_text}" PARENT_SCOPE)
endfunction()

function(compare_first_and_last dir out_result)
    execute_process(
        COMMAND ${launch_one} ${FCOMPARE} --abort_if_not_all_found --rel_tol 0.0 --abs_tol 0.0
                ${dir}/plt00000 ${dir}/${PLTFILE}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/fcompare.log"
        ERROR_FILE "${dir}/fcompare.log"
        TIMEOUT 60
        RESULT_VARIABLE _result)
    set(${out_result} "${_result}" PARENT_SCOPE)
endfunction()

# 1. the held state
run_erf("${HELD_DIR}" plt00000 ${PLTFILE} "max_step=${STEPS}" "erf.check_int=${STEPS}"
        "erf.advance_atmosphere=false" "erf.fixed_dt=${FIXED_DT}")
compare_first_and_last("${HELD_DIR}" held_result)
if(NOT held_result EQUAL 0)
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: erf.advance_atmosphere = false changed the state between plt00000 and ${PLTFILE}: ${held_result} (see ${HELD_DIR}/fcompare.log)")
endif()

# 2. the time reached and the step kept
read_log("${HELD_DIR}/simulation.log" held_log)
string(FIND "${held_log}" "Coarse STEP ${STEPS} ends. ${EXPECTED_END}\n" _pos)
if(_pos EQUAL -1)
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the held run did not print \"Coarse STEP ${STEPS} ends. ${EXPECTED_END}\" (see ${HELD_DIR}/simulation.log)")
endif()

# 3. the control: with the atmosphere advancing the deck's state must change
run_erf("${CONTROL_DIR}" plt00000 ${PLTFILE} "max_step=${STEPS}" "erf.check_int=${STEPS}"
        "erf.fixed_dt=${FIXED_DT}")
read_log("${CONTROL_DIR}/simulation.log" control_log)
string(FIND "${control_log}" "lowering the fixed dt" _pos)
if(_pos EQUAL -1)
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the control run did not lower erf.fixed_dt = ${FIXED_DT} to its CFL limit, so the restart leg cannot show that the held run keeps it (see ${CONTROL_DIR}/simulation.log)")
endif()
compare_first_and_last("${CONTROL_DIR}" control_result)
if(control_result EQUAL 0)
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the control run with the atmosphere advancing left the state unchanged, so this deck cannot show that erf.advance_atmosphere = false holds it")
endif()
# ... and fcompare must have got as far as its table of differences
read_log("${CONTROL_DIR}/fcompare.log" control_fcompare)
if(NOT control_fcompare MATCHES "absolute error")
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: fcompare failed on the control run without reporting a difference (see ${CONTROL_DIR}/fcompare.log)")
endif()

# 4. held after a restart from the control's checkpoint
if(NOT EXISTS "${CONTROL_DIR}/${CHKFILE}/Header")
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the control run wrote no ${CHKFILE}")
endif()
run_erf("${RESTART_DIR}" ${RESTART_PLTFILE} ${RESTART_PLTFILE} "max_step=${_twice}" "erf.check_int=-1"
        "erf.restart=${CONTROL_DIR}/${CHKFILE}"
        "erf.advance_atmosphere=false" "erf.fixed_dt=${FIXED_DT}")
execute_process(
    COMMAND ${launch_one} ${FCOMPARE} --abort_if_not_all_found --rel_tol 0.0 --abs_tol 0.0
            ${CONTROL_DIR}/${PLTFILE} ${RESTART_DIR}/${RESTART_PLTFILE}
    WORKING_DIRECTORY "${RESTART_DIR}"
    OUTPUT_FILE "${RESTART_DIR}/fcompare.log"
    ERROR_FILE "${RESTART_DIR}/fcompare.log"
    TIMEOUT 60
    RESULT_VARIABLE restart_result)
if(NOT restart_result EQUAL 0)
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the held run restarted from ${CHKFILE} does not end with the state of the checkpoint: ${restart_result} (see ${RESTART_DIR}/fcompare.log)")
endif()
string(REGEX MATCH "DT = .*$" _expected_dt "${EXPECTED_END}")
read_log("${RESTART_DIR}/simulation.log" restart_log)
if("${_expected_dt}" STREQUAL "" OR
   NOT restart_log MATCHES "Coarse STEP ${_twice} ends\\. TIME = [^ \n]+ ${_expected_dt}\n")
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the held restart did not end step ${_twice} with \"${_expected_dt}\" (see ${RESTART_DIR}/simulation.log)")
endif()

# 5. the held run's checkpoint, restarted with the atmosphere advancing
if(NOT EXISTS "${HELD_DIR}/${CHKFILE}/Header")
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the held run wrote no ${CHKFILE}")
endif()
set(BACK_DIR "${WORKING_DIRECTORY}/back")
file(REMOVE_RECURSE "${BACK_DIR}")
file(MAKE_DIRECTORY "${BACK_DIR}")
foreach(_f IN LISTS _aux)
    if(NOT IS_DIRECTORY "${_f}")
        file(COPY "${_f}" DESTINATION "${BACK_DIR}")
    endif()
endforeach()
run_erf("${BACK_DIR}" ${RESTART_PLTFILE} ${RESTART_PLTFILE} "max_step=${_twice}" "erf.check_int=-1"
        "erf.restart=${HELD_DIR}/${CHKFILE}" "erf.fixed_dt=${FIXED_DT}")
read_log("${BACK_DIR}/simulation.log" back_log)
string(FIND "${back_log}" "lowering the fixed dt" _pos)
if(_pos EQUAL -1)
    message(FATAL_ERROR "RunHeldAtmosphere.cmake: the run restarted from the held checkpoint with the atmosphere advancing did not lower erf.fixed_dt = ${FIXED_DT} to its CFL limit (see ${BACK_DIR}/simulation.log)")
endif()
