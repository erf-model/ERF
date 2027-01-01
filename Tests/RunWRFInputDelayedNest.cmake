# Run WRFInput_DelayedNest: three levels from wrfinput files whose nests start after the run
# (test_files/WRFInput_DelayedNest). Each leg runs in its own directory under RUN_DIR; then
# check_delayed_nest.py compares them, and the edge leg must stop with the nesting message.
cmake_minimum_required(VERSION 3.20)

if(DEFINED ENV{CRAY_MPICH_DIR})
  set(ENV{MPICH_GPU_SUPPORT_ENABLED} 0)
endif()

foreach(arg PYTHON TEST_DIR RUN_DIR ERF_EXECUTABLE PLOTFILE_READER_DIR SLM_PARAMETER_FILE)
  if("${${arg}}" STREQUAL "")
    message(FATAL_ERROR "RunWRFInputDelayedNest.cmake: ${arg} must be given and non-empty")
  endif()
endforeach()

# The plotfile checker must itself reject both NaNs and values outside its comparison bands.
execute_process(COMMAND "${PYTHON}" "${TEST_DIR}/check_delayed_nest.py" --self-test
  WORKING_DIRECTORY "${RUN_DIR}" OUTPUT_FILE "${RUN_DIR}/checker_self_test.log"
  ERROR_FILE "${RUN_DIR}/checker_self_test.err" RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "WRFInput_DelayedNest checker self-test failed (${status}); inspect ${RUN_DIR}/checker_self_test.err")
endif()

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
  # The SLM leg reads its own files (inputs_glob set around it); the others the plain ones
  if(NOT DEFINED inputs_glob)
    set(inputs_glob "wrfinput_d0*")
  endif()
  file(GLOB inputs "${RUN_DIR}/${inputs_glob}")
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

# erf.regrid_int unset, with the checkpoints the restart legs start from
run_leg(noregrid pass erf.check_int=1)
foreach(chk chk00002 chk00003 chk00004)
  if(NOT EXISTS "${RUN_DIR}/noregrid/${chk}/Header")
    message(FATAL_ERROR "The noregrid leg did not write ${chk}")
  endif()
endforeach()
# The old way to catch a nest that starts late
run_leg(regrid1 pass erf.regrid_int=1)
# From step 3, when d02 exists and d03 does not yet
run_leg(restart pass erf.restart=../noregrid/chk00003)
# From the checkpoints written at the end of the step before each nest starts: the nest is
# made by the regrid at the start of the next step, so neither checkpoint holds it yet
run_leg(restart2 pass erf.restart=../noregrid/chk00002)
run_leg(restart4 pass erf.restart=../noregrid/chk00004)
# Ten steps of 0.2 s sum to 1.9999999999999998 s: d02 must still be made at the step that
# starts there, not one step late
run_leg(dt02 pass erf.fixed_dt=0.2 max_step=24)
# d03 starts with d02: it can only be tagged once level 1 exists
run_leg(same pass erf.nc_init_file_2=wrfinput_d03_same)
# With SLM: each nest reads its land state from its own file into the SLM of its level, so
# that SLM must exist before the read although the level is made during the run (#5559),
# and each nest must hold its own file's land state, which differs from d01's
set(inputs_glob "wrfinput_slm_d0*")
run_leg(slm pass
  erf.nc_init_file_0=wrfinput_slm_d01 erf.nc_init_file_1=wrfinput_slm_d02
  erf.nc_init_file_2=wrfinput_slm_d03 erf.land_surface_model=SLM
  slm.nsoil=4 "slm.soil_dz=0.1 0.3 0.6 1.0" slm.use_parameter_file=true
  slm.parameter_file=${SLM_PARAMETER_FILE} slm.veg_dataset=modis slm.soil_dataset=stas
  erf.plot_lsm=true)
# On a shallow delayed nest, SLM's first ground-energy solve consumes DZS immediately.
# d02 deliberately has different DZS from the configured d01 values: the checker verifies
# that its own file overwrites the deterministic allocation default. TwoStream supplies the
# radiation forcing that exercises that solve.
run_leg(slm_twostream pass
  max_step=4 amr.max_level=1 "amr.ref_ratio_vect=2 2 2" amr.refine_whole_domain_dir=-1
  erf.refinement_indicators=box1 erf.box1.max_level=1
  "erf.box1.in_box_lo_indices=12 8 0" "erf.box1.in_box_hi_indices=23 19 7"
  erf.nc_init_file_0=wrfinput_slm_d01 erf.nc_init_file_1=wrfinput_slm_d02
  erf.land_surface_model=SLM erf.interp_atmos_from_coarse=true
  zlo.type=surface_layer erf.most.z0=0.01 erf.most.zref=2.5
  erf.surface_layer.flux_type=moeng erf.les_type=Smagorinsky erf.Cs=0.1
  slm.nsoil=4 "slm.soil_dz=0.1 0.3 0.6 1.0" slm.use_parameter_file=true
  slm.parameter_file=${SLM_PARAMETER_FILE} slm.veg_dataset=modis slm.soil_dataset=stas
  erf.radiation_model=TwoStream erf.radiation.sw_enabled=true erf.radiation.lw_enabled=true
  erf.radiation.tau_per_layer=0.0125 erf.radiation.tau_lw_per_layer=0.25
  erf.radiation.sw_visible_fraction=0.4 erf.fixed_solar_zenith_angle=0.5
  erf.fixed_total_solar_irradiance=1361 erf.rad_t_sfc=300
  erf.radiation.diag_csv_enable=false erf.radiation.diag_stdout_enable=false erf.plot_lsm=true)
file(READ "${RUN_DIR}/slm_twostream/run.log" slm_twostream_log)
if(NOT slm_twostream_log MATCHES "\\[Level 1 step 1\\] Advanced")
  message(FATAL_ERROR "The slm_twostream leg did not complete level 1's first delayed step; inspect ${RUN_DIR}/slm_twostream/run.log")
endif()
unset(inputs_glob)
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
