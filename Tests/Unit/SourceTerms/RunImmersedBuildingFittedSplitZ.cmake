foreach(name ERF_EXECUTABLE CHECK_EXECUTABLE INPUT_FILE INPUT_DIR TEST_ROOT)
  if(NOT DEFINED ${name} OR "${${name}}" STREQUAL "")
    message(FATAL_ERROR "${name} is required")
  endif()
endforeach()

set(run_dir "${TEST_ROOT}/immersed_building_fitted_split_z")
file(REMOVE_RECURSE "${run_dir}")
file(MAKE_DIRECTORY "${run_dir}")
foreach(file WoA_dx5m_h100m_128x128.txt skyscraper_5m_128x128.txt input_sounding_CBL)
  file(CREATE_LINK "${INPUT_DIR}/${file}" "${run_dir}/${file}" SYMBOLIC)
endforeach()

# Split the mapped mesh into stacked z FABs.  The building roof is above the first tile, so the
# check below distinguishes a full-column roof search from the former bottom-FAB truncation.
execute_process(
  COMMAND "${ERF_EXECUTABLE}" "${INPUT_FILE}"
    "max_step=0" "amr.max_grid_size_x=64" "amr.max_grid_size_y=64" "amr.max_grid_size_z=16"
    "amr.no_box_split_dir=-1"
    "erf.timestepping_type=RK3_NoSubstepping"
    "erf.vert_implicit_fac=0 0 0"
    "erf.plot_int_1=1" "erf.plot_file_1=plt" "erf.plot_vars_1=terrain_IB_mask x_velocity"
  WORKING_DIRECTORY "${run_dir}"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "fitted split-z building run failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${CHECK_EXECUTABLE}" "${run_dir}/plt00000" fitted_split_z
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "fitted split-z building check failed (${result}):\n${stdout}\n${stderr}")
endif()
