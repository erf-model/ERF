foreach(name ERF_EXECUTABLE CHECK_EXECUTABLE INPUT_FILE TEST_ROOT)
  if(NOT DEFINED ${name} OR "${${name}}" STREQUAL "")
    message(FATAL_ERROR "${name} is required")
  endif()
endforeach()

set(run_dir "${TEST_ROOT}/immersed_building_edge_buffer")
file(REMOVE_RECURSE "${run_dir}")
file(MAKE_DIRECTORY "${run_dir}")
# This zero-step test checks only the masks. The unrelated 2-D map-factor
# coarse-to-fine interpolation can raise an invalid-FPE trap in this toy setup.
execute_process(
  COMMAND "${ERF_EXECUTABLE}" "${INPUT_FILE}"
    "max_step=0" "amr.max_level=1" "amr.ref_ratio_vect=2 2 1"
    "amr.max_grid_size=8" "amr.max_grid_size_z=1024"
    "amrex.fpe_trap_invalid=0" "amrex.fpe_trap_zero=0" "amrex.fpe_trap_overflow=0"
    "erf.refinement_indicators=box1" "erf.box1.max_level=1"
    "erf.box1.in_box_lo_indices_crse=4 4 0"
    "erf.box1.in_box_hi_indices_crse=11 11 15"
    "eb2.box_lo=-1 -1 -0.5" "eb2.box_hi=7 7 2.0"
    "erf.if_building_edge_ncells=2"
    "erf.plot_int_1=1" "erf.plot_file_1=plt"
    "erf.plot_vars_1=x_velocity terrain_IB_mask"
  WORKING_DIRECTORY "${run_dir}"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "buffered building run failed (${result}):\n${stdout}\n${stderr}")
endif()

execute_process(
  COMMAND "${CHECK_EXECUTABLE}" "${run_dir}/plt00000" buffered
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "building edge buffer plotfile check failed (${result}):\n${stdout}\n${stderr}")
endif()
