foreach(name ERF_EXECUTABLE CHECK_EXECUTABLE INPUT_FILE TEST_ROOT)
  if(NOT DEFINED ${name} OR "${${name}}" STREQUAL "")
    message(FATAL_ERROR "${name} is required")
  endif()
endforeach()

set(run_dir "${TEST_ROOT}/immersed_building_landmask_restart")
file(REMOVE_RECURSE "${run_dir}")
file(MAKE_DIRECTORY "${run_dir}")

execute_process(
  COMMAND "${ERF_EXECUTABLE}" "${INPUT_FILE}"
    "max_step=1" "erf.is_land=0" "erf.check_int=1" "erf.check_file=chk"
    "erf.plot2d_int_1=1" "erf.plot2d_file_1=plt2dA"
    "erf.plot2d_vars_1=landmask"
  WORKING_DIRECTORY "${run_dir}"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "active water-building run failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${CHECK_EXECUTABLE}" "${run_dir}/plt2dA00001" water_active
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "active water-building landmask check failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${ERF_EXECUTABLE}" "${INPUT_FILE}"
    "erf.restart=chk00001" "max_step=2" "erf.is_land=0"
    "erf.building_if_lev_active=0" "erf.check_int=-1"
    "erf.plot2d_int_1=1" "erf.plot2d_file_1=plt2dB"
    "erf.plot2d_vars_1=landmask"
  WORKING_DIRECTORY "${run_dir}"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "inactive water-building restart failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${CHECK_EXECUTABLE}" "${run_dir}/plt2dB00002" water_restored
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "restored water landmask check failed (${result}):\n${stdout}\n${stderr}")
endif()
