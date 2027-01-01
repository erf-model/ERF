foreach(name ERF_EXECUTABLE CHECK_EXECUTABLE FCOMPARE_EXECUTABLE INPUT_FILE HEIGHT_FILE TEST_ROOT)
  if(NOT DEFINED ${name} OR "${${name}}" STREQUAL "")
    message(FATAL_ERROR "${name} is required")
  endif()
endforeach()

set(run_dir "${TEST_ROOT}/immersed_building_height_restart")
file(REMOVE_RECURSE "${run_dir}")
file(MAKE_DIRECTORY "${run_dir}")

set(common
  "geometry.prob_extent=320 320 160"
  "amr.n_cell=16 16 8"
  "amr.max_grid_size=16"
  "erf.terrain_type=None"
  "eb2.geometry=terrain"
  "erf.buildings_file_name=${HEIGHT_FILE}"
  "erf.check_file=chk"
  "erf.plot2d_int_1=1"
  "erf.plot2d_vars_1=building_heights")

execute_process(
  COMMAND "${ERF_EXECUTABLE}" "${INPUT_FILE}" ${common}
    "max_step=1" "erf.check_int=1" "erf.plot2d_file_1=plt2dA"
  WORKING_DIRECTORY "${run_dir}"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "building-height checkpoint run failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${CHECK_EXECUTABLE}" "${run_dir}/plt2dA00001" building_height
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "initial building-height check failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${ERF_EXECUTABLE}" "${INPUT_FILE}" ${common}
    "erf.restart=chk00001" "max_step=2" "erf.check_int=-1"
    "erf.regrid_level_0_on_restart=1" "amr.max_grid_size_x=8" "amr.max_grid_size_y=8"
    "erf.plot2d_file_1=plt2dB"
  WORKING_DIRECTORY "${run_dir}"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "building-height restart failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${CHECK_EXECUTABLE}" "${run_dir}/plt2dB00002" building_height
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "restarted building-height check failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${FCOMPARE_EXECUTABLE}" -a --rel_tol 0 --abs_tol 0
    "${run_dir}/plt2dA00001" "${run_dir}/plt2dB00002"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "building_heights changed across restart/regrid (${result}):\n${stdout}\n${stderr}")
endif()
