# Run the TwoStream_SEBSoilIce deck (the force-restore soil ice, ERF_ForceRestoreSoilIce.H)
# and check the legs with test_files/TwoStream_SEBSoilIce/check_two_stream_seb_soil_ice.py:
#   cold_off     the deck without its soil-ice lines: the cold soil without freezing;
#   freeze       the deck as it is: the surface and deep water freeze at the rates of Boone
#                et al. (2000) Eqs. 9a and 10a, the latent heat warms T_s and T_deep, and
#                each layer keeps its water;
#   deep_limit   the deck with deep ice beyond the depth limit (Eqs. 13-15): the surface
#                freezes, the deep layer does not;
#   restart      the freeze leg checkpointed half-way and restarted: its last 2D plotfile
#                equals the freeze leg's (the ice and its totals are checkpointed);
#   snow_heat_restart   the snow_heat_freeze leg (below) checkpointed half-way and
#                restarted: its last 2D plotfile equals the snow_heat_freeze leg's;
#   two_level    the freeze leg on two levels, the second made over part of the domain
#                half-way through: the budgets hold on every cell of the finest data;
#   drain_off, drain   the cold soil with gravitational drainage, without the soil ice and
#                with deep ice at the start: the water content is below the field capacity,
#                and above the field capacity of the pores the ice leaves (Eq. 17a), so only
#                the leg with ice drains;
#   warm_off     the deck without its soil-ice lines, with soil above the freezing point;
#   warm_on      the same soil with the soil ice on and no ice: its last 2D plotfile equals
#                the warm_off leg's (fcompare);
#   melt         the warm soil with ice at the start: it melts at the rates of Eqs. 9b and
#                10b and cools T_s and T_deep;
#   snow_off, snow_freeze   the cold_off and freeze legs under 5 kg/m^2 of snow: the rates
#                carry the snow-free fraction (Eq. 8, with the snow layer's p_ng);
#   snow_melt_off, snow_melt   the warm_off and melt legs under 1 kg/m^2 of snow, which melts
#                out in the first step: the soil ice of that step takes the snow-free
#                fraction of the snow at its start (erf-model/ERF#5636);
#   snow_heat_off, snow_heat_freeze   the snow legs with erf.radiation.seb_snow_ageing_enable:
#                the surface layer takes its latent heat, and its rate, with the heat
#                capacity of the surface with snow (Eq. 1; Douville et al. 1995, Eq. 16),
#                the deep layer with C_s (Eq. 2);
#   veg_off, veg_freeze     the cold_off and freeze legs under vegetation: the surface
#                rate carries the canopy factor (Eq. 11), the deep rate does not;
#   veg_ice0     the veg_freeze leg with surface ice at the start: the soil-water factor of
#                the surface moisture uses the wilting point and field capacity of the
#                pores the ice leaves (Eq. 17).
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FEXTRACT FCOMPARE PYTHON_EXE CHECKER
            STEPS DT)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBSoilIce.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBSoilIce.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSoilIce.cmake: ERF executable")
erf_resolve_executable(FEXTRACT "${FEXTRACT}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSoilIce.cmake: fextract")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSoilIce.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBSoilIce.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)

# The values the checker's closed forms use. The porosity is the deck's; the others are
# given to every leg, so that the checker does not rest on their defaults.
set(W_SAT 0.45)
set(C_S 2.0e4)
set(D_S 0.1)
set(D_2 1.0)
set(TAU 86400.0)
# The legs' own values: the deep ice of deep_limit, the ice of melt, the snow of the snow
# legs with its critical snow water equivalent, and the canopy of the veg legs with the
# porosity, field capacity and wilting point of its soil (Noah-MP's sandy loam, category 3:
# MAXSMC, REFSMC, WLTSMC).
set(LIMIT_ICE_DEEP 0.02)
set(MELT_ICE_SFC 0.10)
set(MELT_ICE_DEEP 0.05)
set(DRAIN_ICE_DEEP 0.10)
set(W_FC 0.329)
set(C3_M 1.0)
set(SWE0 5.0)
set(W_CRN 10.0)
# The thin pack of the snow_melt legs: on the warm ground it melts out in the first step.
set(SWE_MELT 1.0)
# The snow of the snow_heat legs: its density at the start and the snow water equivalent
# W_1 of the thermal fraction p_nc (Douville et al. 1995, Eqs. 13 and 17).
set(RHO_N0 100.0)
set(W_1 70.0)
set(LAI 2.0)
set(VEG_W_SAT 0.434)
set(VEG_W_FC 0.312)
set(VEG_W_WILT 0.047)
set(VEG_ICE_SFC 0.05)
set(common
    erf.radiation.seb_surface_heat_capacity=${C_S}
    erf.radiation.seb_moisture_layer_depth_m=${D_S}
    erf.radiation.seb_deep_layer_depth_m=${D_2}
    erf.radiation.seb_restore_timescale_s=${TAU})
set(off_vars "seb_t_sfc seb_q_sfc seb_lh seb_sw_net seb_ground_heat_flux seb_t_deep seb_q_deep seb_rain_total seb_runoff_total")
set(ice_vars "seb_soil_ice_sfc seb_soil_ice_deep seb_soil_freeze_sfc_total seb_soil_melt_sfc_total seb_soil_freeze_deep_total seb_soil_melt_deep_total")
set(snow_vars "seb_snow_swe seb_snow_sublimation_total seb_snow_melt_total")
set(warm erf.rad_t_sfc=299.0 erf.radiation.seb_t_deep_default=280.0
         erf.radiation.seb_q_sfc_default=0.25 erf.radiation.seb_q_deep_default=0.25)
set(snow erf.radiation.seb_snow_enable=true erf.radiation.seb_snow_initial_swe_kg_m2=${SWE0}
         erf.radiation.seb_snow_critical_swe_kg_m2=${W_CRN})

# The deck without its soil-ice inputs (an input cannot be taken away on the command line),
# and the two decks without the porosity, which a soil type sets.
file(STRINGS "${INPUT}" deck_lines)
set(off_deck "${WORKING_DIRECTORY}/TwoStream_SEBSoilIce_off.i")
set(veg_deck "${WORKING_DIRECTORY}/TwoStream_SEBSoilIce_veg.i")
set(veg_off_deck "${WORKING_DIRECTORY}/TwoStream_SEBSoilIce_veg_off.i")
file(WRITE "${off_deck}" "")
file(WRITE "${veg_deck}" "")
file(WRITE "${veg_off_deck}" "")
foreach(line IN LISTS deck_lines)
    set(ice_line FALSE)
    set(porosity_line FALSE)
    if(line MATCHES "^erf\\.radiation\\.seb_soil_(freezing|ice)_")
        set(ice_line TRUE)
    endif()
    if(line MATCHES "^erf\\.radiation\\.seb_soil_porosity")
        set(porosity_line TRUE)
    endif()
    if(NOT ice_line)
        file(APPEND "${off_deck}" "${line}\n")
    endif()
    if(NOT porosity_line)
        file(APPEND "${veg_deck}" "${line}\n")
    endif()
    if(NOT ice_line AND NOT porosity_line)
        file(APPEND "${veg_off_deck}" "${line}\n")
    endif()
endforeach()

# Run DECK in WORKING_DIRECTORY/<name>, writing <log>; FRESH empties the directory first.
# Extra inputs after steps.
function(run_in name log fresh deck steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    if(fresh)
        file(REMOVE_RECURSE "${dir}")
        file(MAKE_DIRECTORY "${dir}")
    endif()
    file(COPY "${input_dir}/input_sounding" DESTINATION "${dir}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${deck}
                max_step=${steps} erf.fixed_dt=${DT}
                ${common}
                ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSoilIce.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

function(same_last_plotfile name_a name_b log)
    string(LENGTH "${STEPS}" _len)
    math(EXPR _pad "5 - ${_len}")
    string(REPEAT "0" ${_pad} _zeros)
    set(last2d "plt2d${_zeros}${STEPS}")
    execute_process(
        COMMAND ${FCOMPARE} --abort_if_not_all_found
                "${WORKING_DIRECTORY}/${name_a}/${last2d}" "${WORKING_DIRECTORY}/${name_b}/${last2d}"
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${log}"
        ERROR_FILE "${log}"
        RESULT_VARIABLE fcompare_result)
    if(NOT fcompare_result EQUAL 0)
        file(READ "${log}" fcompare_output)
        message(FATAL_ERROR "RunTwoStreamSEBSoilIce.cmake: ${last2d} of the ${name_b} leg differs "
                            "from the ${name_a} leg's:\n${fcompare_output}")
    endif()
endfunction()

run_in(cold_off simulation.log TRUE "${off_deck}" ${STEPS} "erf.plot2d_vars_1=${off_vars}")
run_in(freeze simulation.log TRUE "${INPUT}" ${STEPS})
run_in(deep_limit simulation.log TRUE "${INPUT}" ${STEPS}
       erf.radiation.seb_soil_ice_deep_default=${LIMIT_ICE_DEEP})

# The freeze leg checkpointed half-way, then restarted from that checkpoint.
math(EXPR chk_step "${STEPS} / 2")
string(LENGTH "${chk_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(chkfile "chk${_zeros}${chk_step}")
run_in(restart checkpoint.log TRUE "${INPUT}" ${chk_step} erf.check_int=${chk_step})
run_in(restart restart.log FALSE "${INPUT}" ${STEPS} erf.restart=${chkfile})
same_last_plotfile(freeze restart "${WORKING_DIRECTORY}/restart/fcompare.log")

# The freeze leg on two levels. Level 1 covers the middle half of x over the whole depth (the
# balance needs whole columns) and appears half-way through, with the regrid every step and
# no subcycling, so the finest data share the coarse step.
run_in(two_level simulation.log TRUE "${INPUT}" ${STEPS}
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${chk_step}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)

# Drainage toward the field capacity of the pores the deep ice leaves. The deep soil starts
# at the freezing point and the ice is beyond the depth limit, so the deep ice stays.
set(drain erf.radiation.seb_drainage_enable=true erf.radiation.seb_drainage_c3_m=${C3_M}
          erf.radiation.seb_soil_moisture_fc=${W_FC} erf.radiation.seb_t_deep_default=273.16)
run_in(drain_off simulation.log TRUE "${off_deck}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} seb_drainage_total" ${drain})
run_in(drain simulation.log TRUE "${INPUT}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${ice_vars} seb_drainage_total" ${drain}
       erf.radiation.seb_soil_ice_deep_default=${DRAIN_ICE_DEEP})

# Soil above the freezing point: with the soil ice on and no ice, the same answers as
# without it; with ice at the start, it melts.
run_in(warm_off simulation.log TRUE "${off_deck}" ${STEPS} "erf.plot2d_vars_1=${off_vars}" ${warm})
run_in(warm_on simulation.log TRUE "${INPUT}" ${STEPS} "erf.plot2d_vars_1=${off_vars}" ${warm})
same_last_plotfile(warm_off warm_on "${WORKING_DIRECTORY}/warm_on/fcompare.log")
run_in(melt simulation.log TRUE "${INPUT}" ${STEPS} ${warm}
       erf.radiation.seb_soil_ice_sfc_default=${MELT_ICE_SFC}
       erf.radiation.seb_soil_ice_deep_default=${MELT_ICE_DEEP})

# The cold soil under snow.
run_in(snow_off simulation.log TRUE "${off_deck}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${snow_vars}" ${snow})
run_in(snow_freeze simulation.log TRUE "${INPUT}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${ice_vars} ${snow_vars}" ${snow})
# The same snow in the heat capacity of the surface.
set(snow_heat ${snow} erf.radiation.seb_snow_ageing_enable=true
              erf.radiation.seb_snow_initial_density_kg_m3=${RHO_N0}
              erf.radiation.seb_snow_density_min_kg_m3=${RHO_N0}
              erf.radiation.seb_snow_thermal_swe_kg_m2=${W_1})
run_in(snow_heat_off simulation.log TRUE "${off_deck}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${snow_vars} seb_snow_density" ${snow_heat})
run_in(snow_heat_freeze simulation.log TRUE "${INPUT}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${ice_vars} ${snow_vars} seb_snow_density" ${snow_heat})
# The snow_heat_freeze leg checkpointed half-way and restarted: the heat capacity the soil
# ice takes is formed each step from the checkpointed snow, so the restart must match.
run_in(snow_heat_restart checkpoint.log TRUE "${INPUT}" ${chk_step}
       "erf.plot2d_vars_1=${off_vars} ${ice_vars} ${snow_vars} seb_snow_density" ${snow_heat}
       erf.check_int=${chk_step})
run_in(snow_heat_restart restart.log FALSE "${INPUT}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${ice_vars} ${snow_vars} seb_snow_density" ${snow_heat}
       erf.restart=${chkfile})
same_last_plotfile(snow_heat_freeze snow_heat_restart
                   "${WORKING_DIRECTORY}/snow_heat_restart/fcompare.log")

# The warm, icy soil under a thin pack that melts out in the first step: the soil ice of
# that step takes its snow-free fraction from the snow at the start of the step.
set(snow_melt erf.radiation.seb_snow_enable=true
              erf.radiation.seb_snow_initial_swe_kg_m2=${SWE_MELT}
              erf.radiation.seb_snow_critical_swe_kg_m2=${W_CRN})
run_in(snow_melt_off simulation.log TRUE "${off_deck}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${snow_vars}" ${warm} ${snow_melt})
run_in(snow_melt simulation.log TRUE "${INPUT}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} ${ice_vars} ${snow_vars}" ${warm}
       erf.radiation.seb_soil_ice_sfc_default=${MELT_ICE_SFC}
       erf.radiation.seb_soil_ice_deep_default=${MELT_ICE_DEEP} ${snow_melt})

# The cold soil under a canopy: grassland (Noah-MP MODIS category 10) on a sandy loam, with
# the inputs a vegetation type needs. The soil type sets the porosity.
set(veg erf.radiation.seb_vegetation_type=10 erf.radiation.seb_soil_type=3
        erf.radiation.seb_q_sfc_default=0.25 erf.radiation.seb_q_deep_default=0.25
        erf.radiation.seb_leaf_area_index=${LAI}
        erf.radiation.seb_surface_layer_uses_skin=true
        erf.radiation.seb_surface_layer_uses_moisture=true)
run_in(veg_off simulation.log TRUE "${veg_off_deck}" ${STEPS}
       "erf.plot2d_vars_1=${off_vars} seb_veg_fraction seb_soil_factor" ${veg})
set(veg_vars "erf.plot2d_vars_1=${off_vars} ${ice_vars} seb_veg_fraction seb_soil_factor")
run_in(veg_freeze simulation.log TRUE "${veg_deck}" ${STEPS} "${veg_vars}" ${veg})
run_in(veg_ice0 simulation.log TRUE "${veg_deck}" ${STEPS} "${veg_vars}" ${veg}
       erf.radiation.seb_soil_ice_sfc_default=${VEG_ICE_SFC})

execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --fextract "${FEXTRACT}"
            --work-dir "${WORKING_DIRECTORY}"
            --steps ${STEPS} --dt ${DT} --w-sat ${W_SAT} --c-s ${C_S} --d-s ${D_S} --d-2 ${D_2}
            --tau ${TAU} --limit-ice-deep ${LIMIT_ICE_DEEP}
            --melt-ice-sfc ${MELT_ICE_SFC} --melt-ice-deep ${MELT_ICE_DEEP}
            --swe0 ${SWE0} --swe-melt ${SWE_MELT} --w-crn ${W_CRN} --rho-n0 ${RHO_N0} --w-1 ${W_1} --lai ${LAI}
            --veg-w-sat ${VEG_W_SAT} --veg-w-fc ${VEG_W_FC} --veg-w-wilt ${VEG_W_WILT}
            --veg-ice-sfc ${VEG_ICE_SFC}
            --drain-ice-deep ${DRAIN_ICE_DEEP} --w-fc ${W_FC} --c3-m ${C3_M}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/checker.log"
    ERROR_FILE "${WORKING_DIRECTORY}/checker.log"
    RESULT_VARIABLE check_result)
file(READ "${WORKING_DIRECTORY}/checker.log" check_output)
message("${check_output}")
if(NOT check_result EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamSEBSoilIce.cmake: the checker failed: ${check_result}")
endif()
