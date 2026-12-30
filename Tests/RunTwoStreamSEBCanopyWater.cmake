# Run the TwoStream_SEBCanopyWater deck (the water on the leaves of the force-restore surface,
# erf.radiation.seb_canopy_interception, ERF_ForceRestoreCanopyWater.H) in these legs and
# check them with test_files/TwoStream_SEBCanopyWater/check_two_stream_seb_canopy_water.py:
#   off      no reservoir;
#   idle     the reservoir with dry leaves, an upward vapor flux and no rain: every field the
#            off leg writes is the same to the bit at the last step (fcompare);
#   off_c1, idle_c1            the same pair with C1 of the soil water from the soil, which
#            uses the soil's share of the flux (fcompare);
#   off_bare_c1, idle_bare_c1  that pair without a canopy (vegetated fraction 0), where the
#            soil's share must stay 1 (fcompare);
#   evap     0.1 kg/m^2 on the leaves at the start: they dry, and the soil loses E less the
#            leaves' part;
#   wet      full leaves on a wholly vegetated surface: all of E at step 1 is the leaves';
#   dew      a wholly vegetated surface with a skin below the air's dew point, at the
#            largest capacity the input allows: the dew is held on the leaves and the soil
#            water takes none;
#   dew_off  the dew leg without the reservoir: the dew wets the soil, and the reservoir's
#            outputs are -999;
#   rain     Kessler rain from a sounding saturated below 400 m: the leaves take the
#            vegetated fraction, fill and drip, and the water budgets close;
#   restart  the rain leg checkpointed half-way and restarted: its last 2D plotfile equals
#            the rain leg's (fcompare);
#   restart_new   a checkpoint of the off leg restarted with the reservoir: the NOTE that
#            the leaves start from the input, on every rank count;
#   restart_drop  a checkpoint of the evap leg restarted without the reservoir: the NOTE
#            that the water on the leaves is dropped;
#   rain_bb  the rain leg with Ball-Berry stomata;
#   rain_c1  the rain leg with C1 of the soil water from the soil;
#   evap_c1  the evap leg with C1 from the soil: the surface water loses the bare soil's
#            share of the whole flux E, not of E less the leaves' part;
#   two_level  the rain leg with a second level made half-way.
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FEXTRACT FCOMPARE PYTHON_EXE CHECKER
            STEPS RAIN_STEPS DT)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBCanopyWater.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBCanopyWater.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBCanopyWater.cmake: ERF executable")
erf_resolve_executable(FEXTRACT "${FEXTRACT}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBCanopyWater.cmake: fextract")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBCanopyWater.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBCanopyWater.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)

# The deck's canopy and soil, as the checker needs them (the deck holds the same values; the
# depth and period of the surface soil water are the defaults, set here so that the checker
# and the run cannot drift apart).
set(VEG 0.8)
set(LAI 2.0)
set(CAPACITY 0.2)
set(EVAP_W0 0.1)
# The dew leg runs at the upper bound of the input.
set(DEW_CAPACITY 2.0)
# The rain legs: W_rmax = 0.001 * 0.8 * 2 = 0.0016 kg/m^2, below the 0.003 kg/m^2 of rain the
# leaves take in the leg, so that they fill and drip.
set(RAIN_CAPACITY 0.001)
set(D_S 0.1)
set(D2 1.0)
set(TAU_Q 86400.0)
set(common
    erf.radiation.seb_leaf_area_index=${LAI}
    erf.radiation.seb_moisture_layer_depth_m=${D_S}
    erf.radiation.seb_deep_layer_depth_m=${D2}
    erf.radiation.seb_moisture_restore_timescale_s=${TAU_Q})

# Run the deck in WORKING_DIRECTORY/<name>, writing <log>; FRESH empties the directory first.
# Extra inputs after steps.
function(run_in name log fresh sounding steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    if(fresh)
        file(REMOVE_RECURSE "${dir}")
        file(MAKE_DIRECTORY "${dir}")
    endif()
    file(COPY "${input_dir}/${sounding}" DESTINATION "${dir}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${INPUT}
                max_step=${steps} erf.fixed_dt=${DT}
                erf.input_sounding_file=${sounding}
                ${common}
                ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBCanopyWater.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

function(run_leg name sounding steps)
    run_in(${name} simulation.log TRUE "${sounding}" ${steps} ${ARGN})
endfunction()

# The name of the 2D plotfile of a step.
function(plot2d_name out step)
    string(LENGTH "${step}" _len)
    math(EXPR _pad "5 - ${_len}")
    string(REPEAT "0" ${_pad} _zeros)
    set(${out} "plt2d${_zeros}${step}" PARENT_SCOPE)
endfunction()

# Stop unless the last 2D plotfile of leg B equals leg A's (every variable of A in B).
function(same_plotfile a b step what)
    plot2d_name(last ${step})
    execute_process(
        COMMAND ${FCOMPARE} --abort_if_not_all_found
                "${WORKING_DIRECTORY}/${a}/${last}" "${WORKING_DIRECTORY}/${b}/${last}"
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${WORKING_DIRECTORY}/${b}/fcompare.log"
        ERROR_FILE "${WORKING_DIRECTORY}/${b}/fcompare.log"
        RESULT_VARIABLE fcompare_result)
    if(NOT fcompare_result EQUAL 0)
        file(READ "${WORKING_DIRECTORY}/${b}/fcompare.log" fcompare_output)
        message(FATAL_ERROR "RunTwoStreamSEBCanopyWater.cmake: ${what}:\n${fcompare_output}")
    endif()
    message("PASS ${b}: ${last} equals the ${a} leg's")
endfunction()

# The fields a run without the reservoir can write.
set(off_vars "seb_t_sfc seb_q_sfc seb_q_deep seb_lh q_surf seb_rain_total seb_runoff_total seb_drainage_total seb_deficit_total precip_total_accum")

run_leg(off input_sounding ${STEPS} erf.radiation.seb_canopy_interception=false
        "erf.plot2d_vars_1=${off_vars}")
run_leg(idle input_sounding ${STEPS} "erf.plot2d_vars_1=${off_vars}")
same_plotfile(off idle ${STEPS} "the reservoir with dry leaves changed the answers")

# The same with C1 from the soil, whose surface water takes the soil's share of the flux,
# with the deck's canopy and without one.
set(c1 erf.radiation.seb_moisture_c1_from_soil=true)
set(bare erf.radiation.seb_vegetation_fraction=0.0)
run_leg(off_c1 input_sounding ${STEPS} ${c1} erf.radiation.seb_canopy_interception=false
        "erf.plot2d_vars_1=${off_vars} seb_ground_evaporation_share")
run_leg(idle_c1 input_sounding ${STEPS} ${c1}
        "erf.plot2d_vars_1=${off_vars} seb_ground_evaporation_share")
same_plotfile(off_c1 idle_c1 ${STEPS} "the reservoir with dry leaves changed the answers with C1 from the soil")
run_leg(off_bare_c1 input_sounding ${STEPS} ${c1} ${bare} erf.radiation.seb_canopy_interception=false
        "erf.plot2d_vars_1=${off_vars} seb_ground_evaporation_share")
run_leg(idle_bare_c1 input_sounding ${STEPS} ${c1} ${bare}
        "erf.plot2d_vars_1=${off_vars} seb_ground_evaporation_share")
same_plotfile(off_bare_c1 idle_bare_c1 ${STEPS} "the reservoir changed the answers of a surface without a canopy")

run_leg(evap input_sounding ${STEPS} erf.radiation.seb_canopy_water_initial_kg_m2=${EVAP_W0})

# Full leaves over the whole surface: W_rmax = 0.2 * 1 * 2 = 0.4 kg/m^2.
run_leg(wet input_sounding ${STEPS} erf.radiation.seb_vegetation_fraction=1.0
        erf.radiation.seb_canopy_water_initial_kg_m2=0.4)

# A skin at 280 K under air with 8 g/kg (dew point near 283 K at 950 hPa): the vapor flux
# is downward.
set(dew_inputs erf.radiation.seb_vegetation_fraction=1.0 erf.rad_t_sfc=280.0)
run_leg(dew input_sounding ${STEPS} ${dew_inputs}
        erf.radiation.seb_canopy_water_capacity_kg_m2=${DEW_CAPACITY})
# Without the reservoir its outputs are still written, as -999.
run_leg(dew_off input_sounding ${STEPS} ${dew_inputs}
        erf.radiation.seb_canopy_interception=false)

# The rain sounding is saturated below 400 m, so that Kessler makes cloud and rain at once
# (the surface layer's surf_moist matches its surface value, as the sounding reader requires).
set(rain_inputs erf.most.surf_moist=0.024
    erf.radiation.seb_canopy_water_capacity_kg_m2=${RAIN_CAPACITY})
run_leg(rain input_sounding_rain ${RAIN_STEPS} ${rain_inputs})

math(EXPR chk_step "${RAIN_STEPS} / 2")
string(LENGTH "${chk_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(chkfile "chk${_zeros}${chk_step}")
run_in(restart checkpoint.log TRUE input_sounding_rain ${chk_step} ${rain_inputs}
       erf.check_int=${chk_step})
run_in(restart restart.log FALSE input_sounding_rain ${RAIN_STEPS} ${rain_inputs}
       erf.restart=${chkfile})
same_plotfile(rain restart ${RAIN_STEPS} "the restarted run differs from the straight run")

# The two NOTEs of a restart across the input, on the test's rank count.
function(expect_note leg log text)
    file(READ "${WORKING_DIRECTORY}/${leg}/${log}" _log)
    string(FIND "${_log}" "${text}" _at)
    if(_at EQUAL -1)
        message(FATAL_ERROR "RunTwoStreamSEBCanopyWater.cmake: the ${leg} leg did not print '${text}' (see ${WORKING_DIRECTORY}/${leg}/${log})")
    endif()
    string(FIND "${_log}" "${text}" _last REVERSE)
    if(NOT _at EQUAL _last)
        message(FATAL_ERROR "RunTwoStreamSEBCanopyWater.cmake: the ${leg} leg printed '${text}' more than once")
    endif()
    message("PASS ${leg}: the NOTE is printed once")
endfunction()
math(EXPR note_step "${STEPS} / 2")
string(LENGTH "${note_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(note_chk "chk${_zeros}${note_step}")
run_in(restart_new checkpoint.log TRUE input_sounding ${note_step}
       erf.radiation.seb_canopy_interception=false "erf.plot2d_vars_1=${off_vars}"
       erf.check_int=${note_step})
run_in(restart_new restart.log FALSE input_sounding ${STEPS} erf.restart=${note_chk}
       erf.radiation.seb_canopy_water_initial_kg_m2=${EVAP_W0})
expect_note(restart_new restart.log "the checkpoint has no force-restore canopy water")
run_in(restart_drop checkpoint.log TRUE input_sounding ${note_step}
       erf.radiation.seb_canopy_water_initial_kg_m2=${EVAP_W0} erf.check_int=${note_step})
run_in(restart_drop restart.log FALSE input_sounding ${STEPS} erf.restart=${note_chk}
       erf.radiation.seb_canopy_interception=false "erf.plot2d_vars_1=${off_vars}")
expect_note(restart_drop restart.log "the water on the leaves is dropped")

run_leg(rain_bb input_sounding_rain ${RAIN_STEPS} ${rain_inputs}
        erf.radiation.seb_stomatal_resistance=ball_berry)
run_leg(rain_c1 input_sounding_rain ${RAIN_STEPS} ${rain_inputs}
        erf.radiation.seb_moisture_c1_from_soil=true)
run_leg(evap_c1 input_sounding ${STEPS} ${c1}
        erf.radiation.seb_canopy_water_initial_kg_m2=${EVAP_W0})

# The rain leg on two levels. Level 1 covers the middle half of x over the whole depth (the
# balance needs whole columns) and appears half-way through, with the regrid every step and
# no subcycling, so the finest data share the coarse step.
run_leg(two_level input_sounding_rain ${RAIN_STEPS} ${rain_inputs}
        "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
        amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
        amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
        "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
        erf.patch.start_time=${chk_step}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)

execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --fextract "${FEXTRACT}"
            --off-dir "${WORKING_DIRECTORY}/off"
            --evap-dir "${WORKING_DIRECTORY}/evap"
            --wet-dir "${WORKING_DIRECTORY}/wet"
            --dew-dir "${WORKING_DIRECTORY}/dew"
            --dew-off-dir "${WORKING_DIRECTORY}/dew_off"
            --rain-dir "${WORKING_DIRECTORY}/rain"
            --rain-bb-dir "${WORKING_DIRECTORY}/rain_bb"
            --rain-c1-dir "${WORKING_DIRECTORY}/rain_c1"
            --evap-c1-dir "${WORKING_DIRECTORY}/evap_c1"
            --two-level-dir "${WORKING_DIRECTORY}/two_level"
            --steps ${STEPS} --rain-steps ${RAIN_STEPS} --dt ${DT}
            --veg ${VEG} --lai ${LAI} --capacity ${CAPACITY} --dew-capacity ${DEW_CAPACITY}
            --restart-new-dir "${WORKING_DIRECTORY}/restart_new"
            --rain-capacity ${RAIN_CAPACITY} --evap-w0 ${EVAP_W0}
            --d-s ${D_S} --d2 ${D2} --tau-q ${TAU_Q}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/checker.log"
    ERROR_FILE "${WORKING_DIRECTORY}/checker.log"
    RESULT_VARIABLE check_result)
file(READ "${WORKING_DIRECTORY}/checker.log" check_output)
message("${check_output}")
if(NOT check_result EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamSEBCanopyWater.cmake: the checker failed: ${check_result}")
endif()
