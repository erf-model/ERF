# Run WRFInput_DelayedNest: three levels from wrfinput files whose nests start after the run
# (test_files/WRFInput_DelayedNest). Each leg runs in its own directory under RUN_DIR; then
# check_delayed_nest.py compares them, and the edge leg must stop with the nesting message.
cmake_minimum_required(VERSION 3.20)

if(DEFINED ENV{CRAY_MPICH_DIR})
  set(ENV{MPICH_GPU_SUPPORT_ENABLED} 0)
endif()

foreach(arg PYTHON TEST_DIR RUN_DIR ERF_EXECUTABLE PLOTFILE_READER_DIR)
  if("${${arg}}" STREQUAL "")
    message(FATAL_ERROR "RunWRFInputDelayedNest.cmake: ${arg} must be given and non-empty")
  endif()
endforeach()

execute_process(COMMAND "${PYTHON}" "${TEST_DIR}/make_wrfinput.py"
  WORKING_DIRECTORY "${RUN_DIR}" OUTPUT_FILE "${RUN_DIR}/generate.log"
  ERROR_FILE "${RUN_DIR}/generate.err" RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "WRF input generation failed (${status}); inspect ${RUN_DIR}/generate.err")
endif()

# run_leg(<name> <expect: pass|fail> <inputs overrides...>): run the deck in RUN_DIR/<name>
function(run_leg name expect)
  set(dir "${RUN_DIR}/${name}")
  file(REMOVE_RECURSE "${dir}")
  file(MAKE_DIRECTORY "${dir}")
  file(GLOB inputs "${RUN_DIR}/wrfinput_d0*")
  file(COPY ${inputs} DESTINATION "${dir}")
  execute_process(COMMAND "${ERF_EXECUTABLE}" "${TEST_DIR}/WRFInput_DelayedNest.i" ${ARGN}
    WORKING_DIRECTORY "${dir}" OUTPUT_FILE "${dir}/run.log" ERROR_FILE "${dir}/run.err"
    RESULT_VARIABLE status)
  if(expect STREQUAL "pass" AND NOT status EQUAL 0)
    message(FATAL_ERROR "The ${name} leg failed (${status}); inspect ${dir}/run.log and run.err")
  elseif(expect STREQUAL "fail" AND status EQUAL 0)
    message(FATAL_ERROR "The ${name} leg ran to the end but must stop; inspect ${dir}/run.log")
  endif()
endfunction()

# erf.regrid_int unset, with the checkpoint the restart leg starts from
run_leg(noregrid pass erf.check_int=1)
if(NOT EXISTS "${RUN_DIR}/noregrid/chk00003/Header")
  message(FATAL_ERROR "The noregrid leg did not write chk00003")
endif()
# The old way to catch a nest that starts late
run_leg(regrid1 pass erf.regrid_int=1)
# From step 3, when d02 exists and d03 does not yet
run_leg(restart pass erf.restart=../noregrid/chk00003)
# d03 starts with d02: it can only be tagged once level 1 exists
run_leg(same pass erf.nc_init_file_2=wrfinput_d03_same)
# d03 closer to d02's corner than the proper-nesting buffer: stop, do not clip or grow d02
run_leg(edge fail erf.nc_init_file_2=wrfinput_d03_edge)
file(READ "${RUN_DIR}/edge/run.log" edge_log)
file(READ "${RUN_DIR}/edge/run.err" edge_err)
string(APPEND edge_log "${edge_err}")
if(NOT edge_log MATCHES "The level-2 region of wrfinput_d03_edge does not fit inside the level-1 grids")
  message(FATAL_ERROR "The edge leg did not stop with the proper-nesting message; inspect ${RUN_DIR}/edge/run.log")
endif()

execute_process(COMMAND "${PYTHON}" "${TEST_DIR}/check_delayed_nest.py"
  "${RUN_DIR}" "${PLOTFILE_READER_DIR}"
  WORKING_DIRECTORY "${RUN_DIR}" RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "WRFInput_DelayedNest check failed (${status})")
endif()
