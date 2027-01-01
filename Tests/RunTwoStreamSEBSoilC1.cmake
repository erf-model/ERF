# Run the TwoStream_SEBSoilC1 deck (erf.radiation.seb_moisture_c1_from_soil) and the
# WRFInput_SEBTypeMaps deck in the legs below, and check them with
# check_two_stream_seb_soil_c1.py (see Tests/test_files/TwoStream_SEBSoilC1/README.md):
#   on         the deck as it is: C1 of each column from its surface water, every step;
#   off        one step without the input: C1 = 1;
#   on, off    one step of each from the same state: the evaporation of the step enters
#              the surface layer through C1 integrated over the step;
#   melt_on, melt_off   the same pair under 1 kg/m^2 of snow, which melts out in the first
#              step: the melt water enters it through C1 too (the hydrology);
#   veg_on, veg_off     the same pair on VEG_INPUT (loam under grassland, the surface layer
#              with the balance's moisture): C1 takes the bare-soil share of the latent
#              heat only, and the transpiration does not leave the surface layer;
#   veg_under_on, veg_under_off   the veg pair with soil under the canopy;
#   veg_melt_on, veg_melt_off   the veg pair under the melt legs' snow: the snow's
#              sublimation, part of the evaporation, returns to the surface layer at the
#              bare-soil share only, the share the balance took from it;
#   restart    the on leg checkpointed half-way and restarted: its last 2D plotfile equals
#              the on leg's;
#   two_level  the on leg with a level 1 made half-way over the middle half of x
#              (regridded every step, no subcycling): level 1 checked as level 0;
#   map        the WRFInput_SEBTypeMaps deck with erf.radiation.seb_soil_type_from_file and
#              the input: each land column takes C1 of its own ISLTYP. Run only with MAP_DIR
#              (a build with NetCDF and Python's netCDF4);
#   qmax_loam, qmax_silt, qmax_silt_loam   the map leg with rain (Kessler,
#              seb_precipitation_source = microphysics) and seb_prognostic_q_max = 0.45 on a loam map (porosity 0.439),
#              with one column of silt (5, 0.484, no Table 2 texture, so no C1) and with one
#              of silt loam (4, 0.476): the cap must reach the porosity of each category with
#              C1 that holds land, so the first two run and the third stops. With MAP_DIR only.
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT VEG_INPUT WORKING_DIRECTORY FCOMPARE PYTHON_EXE CHECKER STEPS)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSoilC1.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSoilC1.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBSoilC1.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)
set(flag erf.radiation.seb_moisture_c1_from_soil)
# The snow of the melt legs: 1 kg/m^2 on the 299 K skin melts out in the first step, and its
# water reaches the soil through the hydrology (which needs a precipitation source).
set(melt erf.radiation.seb_snow_enable=true erf.radiation.seb_snow_initial_swe_kg_m2=1.0
         erf.radiation.seb_precipitation_source=microphysics)

# Run DECK in WORKING_DIRECTORY/<name>, writing <log>; FRESH empties the directory first.
# Extra inputs after steps.
function(run_in name log fresh deck steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    if(fresh)
        file(REMOVE_RECURSE "${dir}")
        file(MAKE_DIRECTORY "${dir}")
    endif()
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${deck} max_step=${steps} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

function(check mode)
    execute_process(
        COMMAND "${PYTHON_EXE}" "${CHECKER}" ${mode} ${ARGN}
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_VARIABLE _out
        ERROR_VARIABLE _out
        RESULT_VARIABLE _result)
    message("${_out}")
    file(APPEND "${WORKING_DIRECTORY}/checker.log" "${mode} ${ARGN}\n${_out}\n")
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: the ${mode} check failed")
    endif()
endfunction()

file(REMOVE "${WORKING_DIRECTORY}/checker.log")

# The deck reads input_sounding from where it runs.
foreach(leg on off melt_on melt_off veg_on veg_off veg_melt_on veg_melt_off veg_under_on veg_under_off veg_run veg_restart restart two_level)
    file(REMOVE_RECURSE "${WORKING_DIRECTORY}/${leg}")
    file(MAKE_DIRECTORY "${WORKING_DIRECTORY}/${leg}")
    file(COPY "${input_dir}/input_sounding" DESTINATION "${WORKING_DIRECTORY}/${leg}")
endforeach()

run_in(on simulation.log FALSE ${INPUT} ${STEPS})
check(c1 --dir "${WORKING_DIRECTORY}/on" --steps ${STEPS})

run_in(off simulation.log FALSE ${INPUT} 1 ${flag}=false)
check(off --dir "${WORKING_DIRECTORY}/off" --steps 1)
check(pair --on "${WORKING_DIRECTORY}/on" --off "${WORKING_DIRECTORY}/off")

run_in(melt_on simulation.log FALSE ${INPUT} 1 ${melt})
run_in(melt_off simulation.log FALSE ${INPUT} 1 ${melt} ${flag}=false)
check(pair --on "${WORKING_DIRECTORY}/melt_on" --off "${WORKING_DIRECTORY}/melt_off" --min-water 5.0e-3)

set(veg_vars "erf.plot2d_vars_1=seb_t_sfc seb_q_sfc seb_q_deep seb_lh seb_moisture_c1 seb_ground_evaporation_share")
run_in(veg_on simulation.log FALSE ${VEG_INPUT} 1 ${flag}=true "${veg_vars}")
run_in(veg_off simulation.log FALSE ${VEG_INPUT} 1 "${veg_vars}")
check(pair --on "${WORKING_DIRECTORY}/veg_on" --off "${WORKING_DIRECTORY}/veg_off" --share)

# The same pair with soil under the canopy, whose evaporation C1 takes too.
set(under erf.radiation.seb_soil_under_canopy=true)
run_in(veg_under_on simulation.log FALSE ${VEG_INPUT} 1 ${under} ${flag}=true "${veg_vars}")
run_in(veg_under_off simulation.log FALSE ${VEG_INPUT} 1 ${under} "${veg_vars}")
check(pair --on "${WORKING_DIRECTORY}/veg_under_on" --off "${WORKING_DIRECTORY}/veg_under_off" --share)

set(veg_melt_vars "erf.plot2d_vars_1=seb_t_sfc seb_q_sfc seb_q_deep seb_lh seb_moisture_c1 seb_ground_evaporation_share seb_snow_sublimation_total")
run_in(veg_melt_on simulation.log FALSE ${VEG_INPUT} 1 ${melt} ${flag}=true "${veg_melt_vars}")
run_in(veg_melt_off simulation.log FALSE ${VEG_INPUT} 1 ${melt} "${veg_melt_vars}")
check(pair --on "${WORKING_DIRECTORY}/veg_melt_on" --off "${WORKING_DIRECTORY}/veg_melt_off"
      --share --sublimation --min-water 5.0e-3 --rel 1.0e-11)

# Checkpointed half-way, then restarted from that checkpoint.
math(EXPR chk_step "${STEPS} / 2")
string(LENGTH "${chk_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
run_in(restart checkpoint.log FALSE ${INPUT} ${chk_step} erf.check_int=${chk_step})
run_in(restart restart.log FALSE ${INPUT} ${STEPS} erf.restart=chk${_zeros}${chk_step})
string(LENGTH "${STEPS}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(last2d "plt2d${_zeros}${STEPS}")
execute_process(
    COMMAND ${FCOMPARE} --abort_if_not_all_found
            "${WORKING_DIRECTORY}/on/${last2d}" "${WORKING_DIRECTORY}/restart/${last2d}"
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    ERROR_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    RESULT_VARIABLE fcompare_result)
if(NOT fcompare_result EQUAL 0)
    file(READ "${WORKING_DIRECTORY}/restart/fcompare.log" fcompare_output)
    message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: the restarted ${last2d} differs "
                        "from the straight run's:\n${fcompare_output}")
endif()

# The same on the grassland deck, where the share of the latent heat is below 1: every 2D
# plotfile the restart leg writes after its first step is equal to the straight run's, and
# the one it writes at the restart carries the checkpoint's C1 fields, and -999 for the share,
# which is not part of the checkpoint (its seb_lh is the default there, for the same reason).
set(veg_chk "${chk_step}")
string(LENGTH "${veg_chk}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _vzeros)
run_in(veg_run simulation.log FALSE ${VEG_INPUT} ${STEPS} ${flag}=true "${veg_vars}")
run_in(veg_restart checkpoint.log FALSE ${VEG_INPUT} ${chk_step} ${flag}=true "${veg_vars}" erf.check_int=${chk_step})
run_in(veg_restart restart.log FALSE ${VEG_INPUT} ${STEPS} ${flag}=true "${veg_vars}" erf.restart=chk${_vzeros}${chk_step})
file(GLOB veg_plts RELATIVE "${WORKING_DIRECTORY}/veg_restart" "${WORKING_DIRECTORY}/veg_restart/plt2d*")
set(n_veg_compared 0)
foreach(p IN LISTS veg_plts)
    if(p MATCHES "\\.old\\." OR p STREQUAL "plt2d${_vzeros}${chk_step}"
       OR NOT IS_DIRECTORY "${WORKING_DIRECTORY}/veg_run/${p}")
        continue()
    endif()
    execute_process(
        COMMAND ${FCOMPARE} --abort_if_not_all_found
                "${WORKING_DIRECTORY}/veg_run/${p}" "${WORKING_DIRECTORY}/veg_restart/${p}"
        OUTPUT_VARIABLE fc_out ERROR_VARIABLE fc_out RESULT_VARIABLE fc_rc)
    if(NOT fc_rc EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: the restarted grassland ${p} differs "
                            "from the straight run's:\n${fc_out}")
    endif()
    math(EXPR n_veg_compared "${n_veg_compared} + 1")
endforeach()
set(want_veg "${STEPS}")  # 0 .. STEPS but the one written at the restart
check(same --on "${WORKING_DIRECTORY}/veg_run" --off "${WORKING_DIRECTORY}/veg_restart"
      --first ${chk_step})
if(NOT n_veg_compared EQUAL want_veg)
    message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: compared ${n_veg_compared} grassland 2D "
                        "plotfiles of the restart leg, not ${want_veg}")
endif()
message(STATUS "grassland restart: ${n_veg_compared} 2D plotfiles equal to the straight run's")

# Level 1 over the middle half of x, the whole depth (the balance needs whole columns),
# made half-way through and regridded every step, without subcycling.
math(EXPR level_start "${STEPS} / 2")
run_in(two_level simulation.log FALSE ${INPUT} ${STEPS}
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${level_start}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)
check(c1 --dir "${WORKING_DIRECTORY}/two_level" --steps ${STEPS} --levels 2)

if("${MAP_DIR}" STREQUAL "")
    message("RunTwoStreamSEBSoilC1.cmake: no MAP_DIR, so the map leg is not run")
    return()
endif()

# The soil categories of a wrfinput file (the WRFInput_SEBTypeMaps deck holds the soil
# water at 0.18), some of them without a texture in Table 2.
set(map "${WORKING_DIRECTORY}/map")
file(REMOVE_RECURSE "${map}")
file(MAKE_DIRECTORY "${map}")
execute_process(
    COMMAND "${PYTHON_EXE}" "${MAP_DIR}/make_wrfinput.py"
    WORKING_DIRECTORY "${map}"
    OUTPUT_FILE "${map}/make_wrfinput.log"
    ERROR_FILE "${map}/make_wrfinput.log"
    RESULT_VARIABLE _result)
if(NOT _result EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: make_wrfinput.py failed (see ${map}/make_wrfinput.log)")
endif()
run_in(map simulation.log FALSE "${MAP_DIR}/WRFInput_SEBTypeMaps.i" 1 ${flag}=true
       "erf.plot2d_vars_1=seb_q_sfc seb_q_deep seb_t_sfc seb_lh seb_moisture_c1")
check(map --dir "${map}" --wrfinput "${map}/wrfinput_d01" --log "${map}/simulation.log")

# The cap of q_s against the porosity of the map's categories with C1 (ERF::init_seb_type_maps)
function(qmax_leg name expect)
    set(dir "${WORKING_DIRECTORY}/${name}")
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}")
    execute_process(
        COMMAND "${PYTHON_EXE}" "${MAP_DIR}/make_wrfinput.py" --uniform ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/make_wrfinput.log"
        ERROR_FILE "${dir}/make_wrfinput.log"
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: make_wrfinput.py failed (see ${dir}/make_wrfinput.log)")
    endif()
    execute_process(
        COMMAND ${launch} ${TEST_EXE} "${MAP_DIR}/WRFInput_SEBTypeMaps.i" max_step=1 ${flag}=true
                erf.moisture_model=Kessler erf.radiation.seb_precipitation_source=microphysics
                erf.radiation.seb_prognostic_q_max=0.45
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log"
        ERROR_FILE "${dir}/simulation.log"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    file(STRINGS "${dir}/simulation.log" _hits
         REGEX "must be at or above 0[.]476000, the porosity of soil category 4,")
    if("${expect}" STREQUAL "runs")
        if(NOT _result EQUAL 0)
            message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: the ${name} run failed: ${_result} (see ${dir}/simulation.log)")
        endif()
    elseif(_result EQUAL 0 OR NOT _hits)
        message(FATAL_ERROR "RunTwoStreamSEBSoilC1.cmake: the ${name} run did not stop on the cap of q_s (see ${dir}/simulation.log)")
    endif()
endfunction()
qmax_leg(qmax_loam runs)
qmax_leg(qmax_silt runs --land-soil 5)
qmax_leg(qmax_silt_loam stops --land-soil 4)
