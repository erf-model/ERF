# Run the TwoStream_SEBSnowSublimation deck (erf.radiation.seb_snow_direct_sublimation: the
# snow-covered part of a force-restore column sublimates at the potential rate) and check the
# legs with test_files/TwoStream_SEBSnowSublimation/check_two_stream_seb_snow_sublimation.py:
#   direct     the deck: a snowpack on a closed canopy over a soil at its wilting point, in
#              dry air. The column without snow gives no vapor, so the snow takes the whole
#              flux, sublimation = dt LE / L_v per step, and the soil column loses nothing;
#   old        the deck with the input false: the snow gives the part p_ng of the column's
#              evaporation, which is zero (the old against the new);
#   limit      1e-6 kg/m^2 of snow: the first step takes exactly the snow there is;
#   frost      the moist sounding: the flux is downward at the potential rate, the snow takes
#              none of it and the soil column all of it;
#   frost_old  the frost leg with the input false, for the printed comparison;
#   wet        vegetation fraction 0.6 over a soil at 0.25: the snow takes part of the flux
#              and the soil column loses the rest;
#   masking    the deck with the snow density and erf.radiation.seb_snow_canopy_masking: the
#              snow lies on the part the canopy leaves open;
#   restart    the direct leg checkpointed half-way and restarted: its last 2D plotfile equals
#              the direct leg's (the surface layer writes the snow's share again);
#   two_level  the direct leg on two levels, the second made over part of the domain half-way.
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FEXTRACT FCOMPARE PYTHON_EXE CHECKER
            STEPS DT)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBSnowSublimation.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBSnowSublimation.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSnowSublimation.cmake: ERF executable")
erf_resolve_executable(FEXTRACT "${FEXTRACT}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSnowSublimation.cmake: fextract")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSnowSublimation.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBSnowSublimation.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)

# The values the checker's closed forms use: the deck's snow, the snow of the limit leg, the
# depth of the soil column (given to every leg, so that the checker does not rest on its
# default), the snow density of the masking leg and Z0MVT of grassland, MODIS category 10
# (ERF_NoahMPVegetationTable.H).
set(SWE0 30.0)
set(LIMIT_SWE0 1.0e-6)
set(D2 1.0)
set(RHO0 200.0)
set(CANOPY_Z0 0.12)
set(common erf.radiation.seb_deep_layer_depth_m=${D2})

# Run the deck in WORKING_DIRECTORY/<name> with the sounding SOUNDING, writing <log>; FRESH
# empties the directory first. Extra inputs after steps.
function(run_in name log fresh sounding steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    if(fresh)
        file(REMOVE_RECURSE "${dir}")
        file(MAKE_DIRECTORY "${dir}")
    endif()
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${INPUT}
                max_step=${steps} erf.fixed_dt=${DT}
                "erf.input_sounding_file=${input_dir}/${sounding}"
                ${common}
                ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSnowSublimation.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

run_in(direct simulation.log TRUE input_sounding ${STEPS})
run_in(old simulation.log TRUE input_sounding ${STEPS}
       erf.radiation.seb_snow_direct_sublimation=false)
# W_crn as small as the snow, so that half of the column is covered and the potential rate
# over one step is above the snow there is.
run_in(limit simulation.log TRUE input_sounding ${STEPS}
       erf.radiation.seb_snow_initial_swe_kg_m2=${LIMIT_SWE0}
       erf.radiation.seb_snow_critical_swe_kg_m2=${LIMIT_SWE0})
# The sounding reader wants erf.most.surf_moist to be the sounding's surface value; the
# surface layer takes the surface moisture of the balance in its place.
run_in(frost simulation.log TRUE input_sounding_moist ${STEPS} erf.most.surf_moist=0.008)
run_in(frost_old simulation.log TRUE input_sounding_moist ${STEPS} erf.most.surf_moist=0.008
       erf.radiation.seb_snow_direct_sublimation=false)
run_in(wet simulation.log TRUE input_sounding ${STEPS}
       erf.radiation.seb_vegetation_fraction=0.6
       erf.radiation.seb_q_sfc_default=0.25 erf.radiation.seb_q_deep_default=0.25)
run_in(masking simulation.log TRUE input_sounding ${STEPS}
       erf.radiation.seb_snow_ageing_enable=true
       erf.radiation.seb_snow_initial_density_kg_m3=${RHO0}
       erf.radiation.seb_snow_canopy_masking=true)

# The direct leg checkpointed half-way, then restarted from that checkpoint.
math(EXPR chk_step "${STEPS} / 2")
string(LENGTH "${chk_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(chkfile "chk${_zeros}${chk_step}")
run_in(restart checkpoint.log TRUE input_sounding ${chk_step} erf.check_int=${chk_step})
run_in(restart restart.log FALSE input_sounding ${STEPS} erf.restart=${chkfile})
string(LENGTH "${STEPS}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(last2d "plt2d${_zeros}${STEPS}")
execute_process(
    COMMAND ${FCOMPARE} --abort_if_not_all_found
            "${WORKING_DIRECTORY}/direct/${last2d}" "${WORKING_DIRECTORY}/restart/${last2d}"
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    ERROR_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    RESULT_VARIABLE fcompare_result)
if(NOT fcompare_result EQUAL 0)
    file(READ "${WORKING_DIRECTORY}/restart/fcompare.log" fcompare_output)
    message(FATAL_ERROR "RunTwoStreamSEBSnowSublimation.cmake: ${last2d} of the restart leg "
                        "differs from the direct leg's:\n${fcompare_output}")
endif()

# The direct leg on two levels. Level 1 covers the middle half of x over the whole depth (the
# balance needs whole columns) and appears half-way through, with the regrid every step and
# no subcycling, so the finest data share the coarse step.
run_in(two_level simulation.log TRUE input_sounding ${STEPS}
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${chk_step}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)

execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --fextract "${FEXTRACT}"
            --work-dir "${WORKING_DIRECTORY}"
            --steps ${STEPS} --dt ${DT} --swe0 ${SWE0} --limit-swe0 ${LIMIT_SWE0}
            --d2 ${D2} --rho0 ${RHO0} --canopy-z0 ${CANOPY_Z0}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/checker.log"
    ERROR_FILE "${WORKING_DIRECTORY}/checker.log"
    RESULT_VARIABLE check_result)
file(READ "${WORKING_DIRECTORY}/checker.log" check_output)
message("${check_output}")
if(NOT check_result EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamSEBSnowSublimation.cmake: the checker failed: ${check_result}")
endif()
